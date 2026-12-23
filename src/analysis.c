#include "codec2_internal.h"
#include "analysis.h"
#include "nlp.h"
#include "util.h"
#include "exactf.h"
#include "tables.h"

/* bins per radian, rounded twice like in the reference */
#define REF_1_R ((float)(1.0 / (float)(REF_TWO_PI / FFT_ENC)))
#define REF_BIN (FFT_ENC / REF_TWO_PI)

/* (int)((m - 0.5) * Wo * REF_1_R + 0.5) in double */
static inline int harmonic_edge(int m, float Wo)
{
	float k = m - 0.5f, p = k * REF_1_R;
	return exactf_mulround(Wo, p, __builtin_fmaf(k, REF_1_R, -p));
}

/* (int)ceilf((l - 0.5) * Wo * FFT_ENC / 2pi), the division in double */
static inline int voicing_edge(int l, float Wo)
{
	float k = l - 0.5f, p = k * EXACTF_HI(REF_BIN);
	return ceilf_fast(exactf_mul(Wo, p, __builtin_fmaf(k, EXACTF_HI(REF_BIN), -p) + k * EXACTF_LO(REF_BIN)));
}

static void make_analysis_window(
	codec2_encoder_t *c2,
	kiss_fftr_cfg fftr_fwd_cfg,
	float *restrict w,
	float *restrict W)
{
	static const int mp2 = M_PITCH / 2;
	static const int nw2 = NW / 2;
	static const int fe2 = FFT_ENC / 2;

	complex_t *wf = c2->fft_buffer;
	float *wshift = (float *)&c2->fft_buffer[fe2]; /* real input, upper half */

	/* zero time-domain window */
	memset(w, 0, M_PITCH * sizeof(float));

	/* build Hann window */
	float m = 0.0f;

	for (int j = 0; j < NW; j++)
	{
		float val = 0.5f - 0.5f * WINDOW_COS(j);
		int i = mp2 - nw2 + j;
		w[i] = val;
		m += val * val;
	}

	/* normalize (bit-exact with original) */
	const float scale = 1.0f / sqrtf(m * FFT_ENC);
	for (int i = 0; i < M_PITCH; i++)
		w[i] *= scale;

	/* circular shift */
	memset(wshift, 0, FFT_ENC * sizeof(float));
	for (int i = 0; i < nw2; i++)
		wshift[i] = w[i + mp2];

	for (int i = FFT_ENC - nw2, j = mp2 - nw2; i < FFT_ENC; i++, j++)
		wshift[i] = w[j];

	/* real FFT, bins 0..FFT_ENC/2 */
	kiss_fftr(fftr_fwd_cfg, wshift, wf);

	/* rearrange frequency response (real part is even-symmetric) */
	for (int i = 0; i < fe2; i++)
	{
		W[i] = wf[fe2 - i].r; /* == bin i + fe2 */
		W[i + fe2] = wf[i].r;
	}
}

static void hs_pitch_refinement(model_t *restrict model, const float *restrict Pw, float pmin, float pmax, float pstep)
{
	float E;   /* energy for current pitch*/
	float Wo;  /* current "test" fundamental freq. */
	float Wom; /* Wo that maximises E */
	float Em;  /* mamimum energy */

	/* Initialisation */
	model->L = DIVINTF(REF_PI, model->Wo); /* use initial pitch est. for L */
	Wom = model->Wo;
	Em = 0.0f;

	/* Determine harmonic sum for a range of Wo values */
	for (float p = pmin; p <= pmax; p += pstep)
	{
		E = 0.0f;
		Wo = DIVF(REF_TWO_PI, p);

		float bFloat = Wo * REF_1_R;
		float currentB = bFloat; // bin for current harmonic centre

		// limiting m to L=REF_PI/Wo causes problems
		// we test the same number of harmonics per candidate
		for (int m = 1; m <= model->L; m++)
		{
			int b = (int)(currentB + 0.5f);

			// early breaking causes problems
			// reading past Nyquist adds some noise that helps
			// if (b >= FFT_DEC / 2)
			//	break

			E += Pw[b <= FFT_ENC / 2 ? b : FFT_ENC - b];
			currentB += bFloat;
		}

		/* Compare to see if this is a maximum */
		if (E > Em)
		{
			Em = E;
			Wom = Wo;
		}
	}

	model->Wo = Wom;
}

static void two_stage_pitch_refinement(model_t *restrict model, const float *restrict Pw)
{
	float pmin, pmax, pstep; /* pitch refinement minimum, maximum and step */

	/* Coarse refinement */
	pmax = DIVADDF(REF_TWO_PI, model->Wo, 5.0f);
	pmin = DIVADDF(REF_TWO_PI, model->Wo, -5.0f);
	pstep = 1.0f;
	hs_pitch_refinement(model, Pw, pmin, pmax, pstep);

	/* Fine refinement */
	pmax = DIVADDF(REF_TWO_PI, model->Wo, 1.0f);
	pmin = DIVADDF(REF_TWO_PI, model->Wo, -1.0f);
	pstep = 0.25f;
	hs_pitch_refinement(model, Pw, pmin, pmax, pstep);

	/* Limit range */
	if (model->Wo < CEILF_C(REF_TWO_PI / P_MAX))
		model->Wo = (float)(REF_TWO_PI / P_MAX);
	if (model->Wo > FLOORF_C(REF_TWO_PI / P_MIN))
		model->Wo = (float)(REF_TWO_PI / P_MIN);

	model->L = floorf(DIVF(REF_PI, model->Wo));

	/* trap occasional round off issues with floorf() */
	if (model->Wo * model->L >= CEILF_C(DBL(0.95) * REF_PI))
	{
		model->L--;
	}
}

static void estimate_amplitudes(model_t *model, const float *Pw)
{
	for (int m = 1; m <= model->L; m++)
	{
		/* Estimate ampltude of harmonic */
		float den = 0.0f; /* denominator of amplitude expression */

		/* bounds of current harmonic */
		int am = harmonic_edge(m, model->Wo);
		int bm = harmonic_edge(m + 1, model->Wo);

		// clamp
		if (am < 0)
			am = 0;
		if (bm > FFT_ENC / 2)
			bm = FFT_ENC / 2;

		for (int i = am; i < bm; i++)
		{
			den += Pw[i];
		}

		model->A[m] = sqrtf(den);
	}
}

static void est_voicing_mbe(model_t *restrict model, const complex_t *restrict Sw, const float *restrict W)
{
	const float Wo = model->Wo;

	/*
	   Determine the ratio of low frequency to high frequency energy,
	   voiced speech tends to be dominated by low frequency energy,
	   unvoiced by high frequency. This measure can be used to
	   determine if we have made any gross errors.
	*/
	const int l_1000hz = model->L * 1000.0f / (SAMP_RATE / 2);
	const int l_2000hz = model->L * 2000.0f / (SAMP_RATE / 2);
	const int l_4000hz = model->L * 4000.0f / (SAMP_RATE / 2);

	float sig = 1e-4f, elow = 1e-4f, ehigh = 1e-4f;
	for (int l = 1; l <= l_4000hz; l++)
	{
		float t = model->A[l] * model->A[l];

		if (l <= l_2000hz)
		{
			elow += t;
			if (l <= l_1000hz)
				sig += t;
		}
		if (l >= l_2000hz)
			ehigh += t;
	}

	float error = 1e-4f; /* accumulated error between original and synthesised */

	/* Just test across the harmonics in the first 1000 Hz */
	for (int l = 1; l <= l_1000hz; l++)
	{
		complex_t Am; /* amplitude sample for this band */

		Am.r = 0.0f;
		Am.i = 0.0f;

		float den = 0.0f; /* denominator of Am expression */

		int al = voicing_edge(l, Wo);
		int bl = voicing_edge(l + 1, Wo);

		/* Estimate amplitude of harmonic assuming harmonic is totally voiced */
		int offset = FFT_ENC / 2 - MULROUNDF(l * Wo, REF_BIN); /* centers Hw[] about current harmonic */

		if (offset < -al)
			offset = -al;
		if (offset + bl >= FFT_ENC)
			offset = FFT_ENC - bl - 1;

		const float *restrict Wp = &W[offset];

		if (al < 0)
			al = 0;
		if (bl > FFT_ENC)
			bl = FFT_ENC;

		for (int m = al; m < bl; m++)
		{
			float w = Wp[m];

			Am.r += Sw[m].r * w;
			Am.i += Sw[m].i * w;
			den += w * w;
		}

		if (den < 1e-12f)
			continue;

		Am.r = Am.r / den;
		Am.i = Am.i / den;

		/* Determine error between estimated harmonic and original */
		for (int m = al; m < bl; m++)
		{
			float dr = Sw[m].r - Am.r * Wp[m];
			float di = Sw[m].i - Am.i * Wp[m];
			error += dr * dr;
			error += di * di;
		}
	}

	if (10.0f * log10f(sig / error) > (float)V_THRESH)
		model->voiced = 1;
	else
		model->voiced = 0;

	const float eratio = 10.0f * log10f(elow / ehigh);

	/* post processing, helps clean up some voicing errors ------------------*/
	/* Look for Type 1 errors, strongly V speech that has been
	   accidentally declared UV */
	if (model->voiced == 0)
		if (eratio > 10.0f)
			model->voiced = 1;

	/* Look for Type 2 errors, strongly UV speech that has been
	   accidentally declared V */
	if (model->voiced == 1)
	{
		if (eratio < -10.0f)
			model->voiced = 0;

		/* A common source of Type 2 errors is the pitch estimator
		   gives a low (50Hz) estimate for UV speech, which gives a
		   good match with noise due to the close harmoonic spacing.
		   These errors are much more common than people with 50Hz3
		   pitch, so we have just a small eratio threshold. */
		static const float sixty = 60.0 * REF_TWO_PI / SAMP_RATE;
		if ((eratio < -4.0f) && (model->Wo <= sixty))
			model->voiced = 0;
	}
}

static void dft_speech(kiss_fftr_cfg fftr_fwd_cfg, complex_t *Sw, const float *Sn, const float *w)
{
	/* real input lives in the upper half of the scratch buffer, kiss_fftr()
	   consumes all of it (into its private tmpbuf) before writing any output */
	float *x = (float *)&Sw[FFT_ENC / 2];
	memset(x, 0, FFT_ENC * sizeof(float));

	/* Centre analysis window on time axis */
	for (int i = 0; i < NW / 2; i++)
		x[i] = Sn[i + M_PITCH / 2] * w[i + M_PITCH / 2];
	for (int i = 0; i < NW / 2; i++)
		x[FFT_ENC - NW / 2 + i] = Sn[i + M_PITCH / 2 - NW / 2] * w[i + M_PITCH / 2 - NW / 2];

	kiss_fftr(fftr_fwd_cfg, x, Sw); /* bins 0..FFT_ENC/2 */
}

void analyse_one_frame(
	codec2_encoder_t *c2,
	model_t *model,
	const int16_t *speech)
{
	complex_t *Sw = c2->fft_buffer; // reuse scratch array
	float pitch;

	/* Read input speech */
	for (int i = 0; i < M_PITCH - N_SAMP; i++)
		c2->Sn[i] = c2->Sn[i + N_SAMP];
	for (int i = 0; i < N_SAMP; i++)
		c2->Sn[i + M_PITCH - N_SAMP] = speech[i];

	dft_speech(c2->fftr_fwd_cfg, Sw, c2->Sn, c2->w);

	/* Estimate pitch */
	nlp(&c2->nlp, c2->Sn, &pitch, &c2->prev_f0_enc);
	model->Wo = DIVF(REF_TWO_PI, pitch);
	model->L = DIVINTF(REF_PI, model->Wo);

	/* power spectrum, kept in the unused upper half of the scratch buffer */
	float *Pw = (float *)&Sw[FFT_ENC / 2 + 1];
	for (int i = 0; i <= FFT_ENC / 2; i++)
		Pw[i] = Sw[i].r * Sw[i].r + Sw[i].i * Sw[i].i;

	/* estimate model parameters */
	two_stage_pitch_refinement(model, Pw);

	/* estimate phases */
	estimate_amplitudes(model, Pw);
	est_voicing_mbe(model, Sw, c2->W);
}

void analysis_init(codec2_encoder_t *c2)
{
	make_analysis_window(c2, c2->fftr_fwd_cfg, c2->w, c2->W);
}
