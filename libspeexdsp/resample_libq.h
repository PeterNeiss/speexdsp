/* The kernels of resample_libq.cpp, for resample.c under USE_LIBQ. */
#ifndef RESAMPLE_LIBQ_H
#define RESAMPLE_LIBQ_H

#ifdef __cplusplus
#include <cstdint>
extern "C" {
#else
#include <stdint.h>
#define OVERRIDE_INNER_PRODUCT_SINGLE
#define OVERRIDE_INTERPOLATE_PRODUCT_SINGLE
#define OVERRIDE_CUBIC_COEF
#endif

int32_t inner_product_single(const int16_t *a, const int16_t *b, unsigned int len);
int32_t interpolate_product_single(const int16_t *a, const int16_t *b, unsigned int len, uint32_t oversample,
                                   const int16_t *frac);
/* frac_num / den_rate of the way through a table with oversample points per input sample: the point before it, and the
   rest in Q15. */
int sinc_table_position(uint32_t frac_num, uint32_t oversample, uint32_t den_rate, int16_t *frac);
void cubic_coef(int16_t x, int16_t interp[4]);

#ifdef __cplusplus
}
#endif

#endif
