#include "codec2_internal.h"
#include "util.h"
#include "exactf.h"

/* faster than atan2f(), but approximate (good enough) */
float fast_atan2f(float y, float x)
{
	static const float ONEQTR_PI = C2_PI * 0.25f;
	static const float THRQTR_PI = C2_PI * 0.75f;

	float r, angle;
	float abs_y = fabsf(y) + 1e-12f;

	if (x < 0.0f)
	{
		r = (x + abs_y) / (abs_y - x);
		angle = THRQTR_PI;
	}
	else
	{
		r = (x - abs_y) / (x + abs_y);
		angle = ONEQTR_PI;
	}
	angle += (0.1963f * r * r - 0.9817f) * r;
	return (y < 0.0f) ? -angle : angle;
}

/* Note: the domain is restricted to [0, pi] */
/* this is enough for LSP space and avoids all the cosf() overhead */
float fast_cosf(float x)
{
	static const float PI_2 = C2_PI / 2.0f;
	float sign = 1.0f;

	/* Fold to [0, pi/2] */
	if (x > PI_2)
	{				  /* pi/2 */
		x = SUBFROMF(C2_PI, x); /* pi - x */
		sign = -1.0f;
	}

	/* Even polynomial Horner evaluation */
	float x2 = x * x;
	float p = (((2.323747198784698e-5f * x2 - 0.001385741491153336f) * x2 + 0.04166409053859771f) * x2 - 0.4999992686979083f) * x2 + 0.999999967262265f;

	return sign * p;
}
