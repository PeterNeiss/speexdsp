/* The fixed-point kernels of the resampler with libq (https://github.com/PeterNeiss/libq), for USE_LIBQ.
   They give the same output as the C code of resample.c, bit for bit, where that does not overflow. */

#include <cstdint>

#include <q/id.hpp>

#include "resample_libq.h"

namespace
{

using namespace q::literals;
using q::id;

/* Samples and filter coefficients are Q15: whole numbers of 1/32768, in 16 bits. A product is Q30. */
using q15 = id<"[-32768..32767]">;
/* What the resampler puts out: full scale is the same up and down. */
using output = id<"[-32767..32767] clamp|round_floor">;
/* The sum of up to 2^16 products. */
using total = id<"[-0x1p46..0x1p46] unsafe">;

constexpr q15 sample(std::int16_t raw) { return q15::from_raw(raw, q::unsafe); }

/* From Q30 to the nearest Q15, a tie upwards. */
template <class T>
constexpr std::int32_t round_output(const T &x)
{
   return output{(x + 16384_q) / 32768_q}.raw();
}

} /* namespace */

extern "C" std::int32_t inner_product_single(const std::int16_t *a, const std::int16_t *b, unsigned int len)
{
   total sum{0};
   for (unsigned int i = 0; i < len; ++i)
      sum += sample(a[i]) * sample(b[i]);
   return round_output(sum);
}

extern "C" std::int32_t interpolate_product_single(const std::int16_t *a, const std::int16_t *b, unsigned int len,
                                                   std::uint32_t oversample, const std::int16_t *frac)
{
   total sum[4]{};
   for (unsigned int i = 0; i < len; ++i, b += oversample)
      for (int k = 0; k < 4; ++k)
         sum[k] += sample(a[i]) * sample(b[k]);

   const auto part = [&](int k) { return div(sample(frac[k]) * sum[k], 32768_q, q::round_floor); };
   return round_output(part(0) + part(1) + part(2) + part(3));
}

extern "C" int sinc_table_position(std::uint32_t frac_num, std::uint32_t oversample, std::uint32_t den_rate,
                                   std::int16_t *frac)
{
   using rate = id<"[1..4294967295]">;
   using point = id<"[0..256] clamp">;

   const rate den{den_rate, q::unsafe};
   const auto position = id<"[0..4294967295]">{frac_num} * point{oversample};
   const auto [before, rest] = divmod(position, den);
   *frac = id<"[0..32767] clamp|round_half_away">{div(rest * 32768_q, den, q::round_half_away)}.raw();
   return point{before}.to<int>();
}

/* The coefficients that interpolate between four points of the sinc table, for a position x in [0, 1). */
extern "C" void cubic_coef(std::int16_t x_raw, std::int16_t interp[4])
{
   /* From Q30 to Q15 (the position's own rounding can reach 1). */
   using unit = id<"[-32768..32768] clamp|round_floor">;
   const auto to_q15 = [](auto product) { return unit{(product + 16384_q) / 32768_q}; };

   const auto x = sample(x_raw);
   const unit x2 = to_q15(x * x);
   const unit x3 = to_q15(x * x2);

   const q15 c0{to_q15(x * -5460_q + x3 * 5461_q), q::clamp};
   const q15 c1{x + (x2 - x3) / 2_q, q::clamp | q::round_floor};
   const q15 c3{to_q15(x * -10922_q + x2 * 16384_q - x3 * 5461_q), q::clamp};
   /* The four add up to 1, which Q15 does not hold. */
   const q15 c2{32768_q - c0 - c1 - c3, q::clamp};

   interp[0] = c0.raw();
   interp[1] = c1.raw();
   interp[2] = c2.raw();
   interp[3] = c3.raw();
}
