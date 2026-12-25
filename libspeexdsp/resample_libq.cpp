/* The fixed-point kernels of the resampler with libq (https://github.com/PeterNeiss/libq), for USE_LIBQ.
   They give the same output as the C code of resample.c, bit for bit, where that does not overflow. */

#include <cstdint>

#include <q/id.hpp>

#include "resample_libq.h"

namespace
{

using namespace q::literals;
using q::id;

/* Samples and filter coefficients are Q15, and what an int16_t holds is the number's raw. A product is Q30. */
using q15 = id<"[-1..1) 1/32768">;
/* What the resampler puts out: full scale is the same up and down. */
using output = id<"[-32767/32768..32767/32768] 1/32768 clamp|round_floor">;
/* The sum of up to 2^16 products. */
using total = id<"[-0x1p16..0x1p16] 0x1p-30 unsafe">;
/* The sum over one half of a filter, in 32 bits. The magnitudes of all its coefficients add up to 3.1 at the most, which
   would not fit, but those of either half to 1.8 (libq/coefficients.c checks it): no input can take it out of its range. */
using half_total = id<"[-2..2) 0x1p-30 unsafe">;

constexpr q15 sample(std::int16_t raw) { return q15::from_raw(raw, q::unsafe); }

half_total sum_of_half(const std::int16_t *a, const std::int16_t *b, unsigned int len)
{
   half_total sum{0};
   for (unsigned int i = 0; i < len; ++i)
      sum += sample(a[i]) * sample(b[i]);
   return sum;
}

/* Rounded down after adding half a step: to the nearest, a tie upwards. */
constexpr auto half_step = 0x1p-16_q;

} /* namespace */

extern "C" std::int32_t inner_product_single(const std::int16_t *a, const std::int16_t *b, unsigned int len)
{
   const unsigned int half = len / 2; /* (a filter's length is a multiple of 8) */
   const auto sum = sum_of_half(a, b, half) + sum_of_half(a + half, b + half, half);
   return output{sum + half_step}.raw();
}

extern "C" std::int32_t interpolate_product_single(const std::int16_t *a, const std::int16_t *b, unsigned int len,
                                                   std::uint32_t oversample, const std::int16_t *frac)
{
   total sum[4]{};
   for (unsigned int i = 0; i < len; ++i, b += oversample)
      for (int k = 0; k < 4; ++k)
         sum[k] += sample(a[i]) * sample(b[k]);

   using part = id<"[-0x1p16..0x1p16] 0x1p-30 round_floor">;
   const auto scaled = [&](int k) { return part{sample(frac[k]) * sum[k]}; };
   return output{scaled(0) + scaled(1) + scaled(2) + scaled(3) + half_step}.raw();
}

extern "C" int sinc_table_position(std::uint32_t frac_num, std::uint32_t oversample, std::uint32_t den_rate,
                                   std::int16_t *frac)
{
   using rate = id<"[1..4294967295]">;
   using point = id<"[0..256] clamp">;
   using fraction = id<"[0..1) 1/32768 clamp|round_half_away">;

   const rate den{den_rate, q::unsafe};
   const auto position = id<"[0..4294967295]">{frac_num} * point{oversample};
   const auto [before, rest] = divmod(position, den);
   *frac = static_cast<std::int16_t>(div<fraction>(rest, den).raw());
   return point{before}.to<int>();
}

/* The coefficients that interpolate between four points of the sinc table, for a position x in [0, 1). */
extern "C" void cubic_coef(std::int16_t x_raw, std::int16_t interp[4])
{
   /* From Q30 to Q15 (the position's own rounding can reach 1). */
   using unit = id<"[-1..1] 1/32768 clamp|round_floor">;
   const auto to_q15 = [](auto product) { return unit{product + half_step}; };
   constexpr auto sixth = "5461/32768"_q;
   constexpr auto third = "10922/32768"_q;

   const auto x = sample(x_raw);
   const unit x2 = to_q15(x * x);
   const unit x3 = to_q15(x * x2);

   /* (The C code's -1/6 is one step nearer 0 than its 1/6.) */
   const q15 c0{to_q15(x3 * sixth - x * "5460/32768"_q), q::clamp};
   const q15 c1{x + (x2 - x3) / 2_q, q::clamp | q::round_floor};
   const q15 c3{to_q15(x2 / 2_q - x * third - x3 * sixth), q::clamp};
   /* The four add up to 1, which Q15 does not hold. */
   const q15 c2{1_q - c0 - c1 - c3, q::clamp};

   interp[0] = c0.raw();
   interp[1] = c1.raw();
   interp[2] = c2.raw();
   interp[3] = c3.raw();
}
