#ifndef CODEC2_MOD_TABLES_H
#define CODEC2_MOD_TABLES_H

#include "kiss_fft.h"

#if C2M_COMPUTE_TABLES

#define WINDOW_COS(j) cosf(MULF((float)(j), REF_TWO_PI / (NW - 1)))
#define NLP_WINDOW_COS(i) cosf(MULF((float)(i), 2 * REF_PI / (NDEC - 1)))

#else

/* Cosines and sines behind the windows and the FFT, as glibc's cosf()/sinf() return them on x86-64, where the
   reference bitstream comes from. Other libraries round some of these values differently, enough to change bits. */
extern const kiss_fft_cpx fft_twiddles[256];
extern const kiss_fft_cpx fftr_twiddles[64];
extern const float window_cos[279];
extern const float nlp_window_cos[64];

#define WINDOW_COS(j) window_cos[j]
#define NLP_WINDOW_COS(i) nlp_window_cos[i]

#endif

#endif /* CODEC2_MOD_TABLES_H */
