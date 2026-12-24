#include "fixed.h"
#include "tables.h"
#include "util.h"

int32_t fixed_log2(uint64_t x)
{
    return fixed_log2_inline(x);
}

uint32_t fixed_exp2(int32_t x, int q)
{
    return fixed_exp2_inline(x, q);
}

/* cos(pi * k / 320) in Q30, k is a frequency in steps of 12.5 Hz */
int32_t lsp_cos(int k)
{
    k %= 640;
    if (k > 320)
        k = 640 - k;

    return k > 160 ? -c2m_lsp_cos[320 - k] : c2m_lsp_cos[k];
}

/* angle of x + jy, 2^32 is a full turn, based on the DM32 decoder by Henri Lavikainen, OH6HL */
uint32_t fixed_atan2(int32_t y, int32_t x)
{
    uint32_t ax = x < 0 ? 0u - (uint32_t)x : (uint32_t)x;
    uint32_t ay = y < 0 ? 0u - (uint32_t)y : (uint32_t)y;

    if ((ax | ay) == 0)
        return 0;

    int s = 17 - clz32(ax | ay); /* the larger one gets 15 bits */
    if (s > 0)
    {
        ax >>= s;
        ay >>= s;
    }
    else
    {
        ax <<= -s;
        ay <<= -s;
    }

    int swap = ay > ax;
    uint32_t t = swap ? (ax << 16) / ay : (ay << 16) / ax;
    uint32_t i = t >> 8;
    uint32_t a = c2m_atan[i];

    if (i < 256)
        a += ((c2m_atan[i + 1] - a) * (t & 255)) >> 8;
    if (swap)
        a = (1u << 30) - a;
    if (x < 0)
        a = (1u << 31) - a;

    return y < 0 ? 0u - a : a;
}
