/* The resampler with the C kernels and with those of resample_libq.cpp: the same output for every pair of rates whose
   reduced output rate fits 15 bits, on noise, a sweep and a square wave; and a clean tone for a pair past 16 bits.
   With an argument, it times both. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#define DECLARE(prefix) \
   void *prefix##_resampler_init(uint32_t channels, uint32_t in, uint32_t out, int quality, int *error); \
   void prefix##_resampler_destroy(void *state); \
   int prefix##_resampler_process_int(void *state, uint32_t channel, const int16_t *in, uint32_t *in_len, \
                                      int16_t *out, uint32_t *out_len);
DECLARE(c)
DECLARE(libq)

enum { N = 8192, MAX_OUT = N * 30 };
static int16_t in[N], out_c[MAX_OUT], out_libq[MAX_OUT];

static uint64_t state = 88172645463325252u;
static int16_t noise(void)
{
   state ^= state << 13;
   state ^= state >> 7;
   state ^= state << 17;
   return (int16_t)state;
}

static uint32_t resample(int libq, uint32_t from, uint32_t to, int quality, int16_t *out)
{
   int error;
   uint32_t in_len = N, out_len = MAX_OUT;
   void *s = (libq ? libq_resampler_init : c_resampler_init)(1, from, to, quality, &error);
   (libq ? libq_resampler_process_int : c_resampler_process_int)(s, 0, in, &in_len, out, &out_len);
   (libq ? libq_resampler_destroy : c_resampler_destroy)(s);
   return out_len;
}

static uint32_t gcd(uint32_t a, uint32_t b) { return b ? gcd(b, a % b) : a; }

/* The signal to noise ratio of a 1 kHz tone, in dB. */
static double tone_quality(int libq, uint32_t from, uint32_t to)
{
   const double step = 2 * 3.14159265358979323846 * 1000;
   double cc = 0, ss = 0, cs = 0, yc = 0, ys = 0, yy = 0, rest = 0;
   for (int i = 0; i < N; ++i)
      in[i] = (int16_t)lrint(16000 * sin(step * i / from));
   const uint32_t n = resample(libq, from, to, 4, out_c);
   for (uint32_t i = n / 4; i < n * 3 / 4; ++i)
   {
      const double c = cos(step * i / to), s = sin(step * i / to), y = out_c[i];
      cc += c * c; ss += s * s; cs += c * s; yc += y * c; ys += y * s; yy += y * y;
   }
   const double det = cc * ss - cs * cs, a = (yc * ss - ys * cs) / det, b = (ys * cc - yc * cs) / det;
   for (uint32_t i = n / 4; i < n * 3 / 4; ++i)
   {
      const double e = out_c[i] - a * cos(step * i / to) - b * sin(step * i / to);
      rest += e * e;
   }
   return 10 * log10((yy - rest) / rest);
}

static double nanoseconds(int libq, uint32_t from, uint32_t to, int quality)
{
   double best = 1e9;
   for (int i = 0; i < N; ++i)
      in[i] = noise();
   for (int k = 0; k < 40; ++k)
   {
      struct timespec a, b;
      int error;
      uint32_t in_len = N, n = MAX_OUT;
      void *s = (libq ? libq_resampler_init : c_resampler_init)(1, from, to, quality, &error);
      clock_gettime(CLOCK_MONOTONIC, &a);
      (libq ? libq_resampler_process_int : c_resampler_process_int)(s, 0, in, &in_len, out_c, &n);
      clock_gettime(CLOCK_MONOTONIC, &b);
      (libq ? libq_resampler_destroy : c_resampler_destroy)(s);
      const double t = ((b.tv_sec - a.tv_sec) * 1e9 + (b.tv_nsec - a.tv_nsec)) / n;
      best = t < best ? t : best;
   }
   return best;
}

int main(int argc, char **argv)
{
   static const uint32_t rates[] = {8000, 11025, 12000, 16000, 22050, 24000, 32000, 44100, 48000, 88200, 96000, 192000};
   const int n = sizeof rates / sizeof *rates;
   int runs = 0, differ = 0;
   (void)argv;

   if (argc > 1)
   {
      static const uint32_t pairs[][2] = {{44100, 48000}, {48000, 44100}, {48000, 16000}};
      for (int p = 0; p < 3; ++p)
         for (int quality = 4; quality <= 10; quality += 6)
            printf("%u -> %u, quality %2d: C %5.1f ns, libq %5.1f ns per output sample\n", pairs[p][0], pairs[p][1],
                   quality, nanoseconds(0, pairs[p][0], pairs[p][1], quality),
                   nanoseconds(1, pairs[p][0], pairs[p][1], quality));
      return 0;
   }
   for (int a = 0; a < n; ++a)
      for (int b = 0; b < n; ++b)
         for (int quality = 0; a != b && quality <= 10; ++quality)
            for (int signal = 0; signal < 3; ++signal)
            {
               if (rates[b] / gcd(rates[a], rates[b]) > 32767)
                  continue;
               for (int i = 0; i < N; ++i)
                  in[i] = signal == 0 ? noise() : signal == 1 ? (int16_t)(32767 * sin(i * (double)i * 1e-4))
                                                              : i / (1 + quality) & 1 ? 32767 : -32768;
               const uint32_t len = resample(0, rates[a], rates[b], quality, out_c);
               ++runs;
               differ += len != resample(1, rates[a], rates[b], quality, out_libq)
                         || memcmp(out_c, out_libq, len * sizeof *out_c) != 0;
            }
   printf("%d runs, %d differ\n", runs, differ);

   const double quality_c = tone_quality(0, 44101, 96000), quality_libq = tone_quality(1, 44101, 96000);
   printf("44101 -> 96000, 1 kHz: signal to noise %.1f dB with C, %.1f dB with libq\n", quality_c, quality_libq);
   return runs == 0 || differ != 0 || quality_libq < 80;
}
