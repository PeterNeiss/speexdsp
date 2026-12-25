/* What resample_libq.cpp takes for granted of every filter: the magnitudes of the coefficients of either half add up to
   less than 2, so the sum over a half fits 32 bits for any input. And its length is even. */
#include <stdio.h>

#define OUTSIDE_SPEEX
#define FIXED_POINT
#define RANDOM_PREFIX coefficients
#include "resample.c"

int main(void)
{
   static const spx_uint32_t rates[] = {1000, 8000, 11025, 12000, 16000, 22050, 24000, 32000, 44100, 48000, 88200, 96000, 192000};
   const int n = sizeof rates / sizeof *rates;
   long most = 0, whole = 0;
   int filters = 0, odd = 0;

   for (int a = 0; a < n; ++a)
      for (int b = 0; b < n; ++b)
         for (int quality = 0; quality <= 10; ++quality)
         {
            int error;
            SpeexResamplerState *s = speex_resampler_init(1, rates[a], rates[b], quality, &error);
            if (s->resampler_ptr == resampler_basic_direct_single)
               for (spx_uint32_t k = 0; k < s->den_rate; ++k)
               {
                  long half[2] = {0, 0};
                  for (spx_uint32_t j = 0; j < s->filt_len; ++j)
                     half[j >= s->filt_len / 2] += abs(s->sinc_table[k * s->filt_len + j]);
                  most = IMAX(most, IMAX(half[0], half[1]));
                  whole = IMAX(whole, half[0] + half[1]);
                  odd += s->filt_len % 2;
                  ++filters;
               }
            speex_resampler_destroy(s);
         }
   printf("%d filters: the magnitudes add up to %.3f, those of a half to %.3f\n", filters, whole / 32768.0, most / 32768.0);
   return filters == 0 || odd != 0 || most >= 2 * 32768;
}
