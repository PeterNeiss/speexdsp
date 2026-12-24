# The resampler's fixed-point kernels on libq

The branch `libq` of this fork computes the fixed-point resampler with
[libq](https://github.com/PeterNeiss/libq), a C++26 library for numbers whose
range and step size are part of the type. It is an experiment and not connected
with Xiph.Org.

`USE_LIBQ` takes the place of `USE_SSE` and `USE_NEON`: `resample.c` then calls
[`resample_libq.cpp`](../libspeexdsp/resample_libq.cpp) for the two inner
products, the interpolation coefficients and the position in the sinc table.

```cpp
using q15 = id<"[-1..1) 1/32768">;   // its raw is the int16_t
using output = id<"[-32767/32768..32767/32768] 1/32768 clamp|round_floor">;

total sum{0};
for (unsigned int i = 0; i < len; ++i)
   sum += sample(a[i]) * sample(b[i]);
return output{sum + half_step}.raw();
```

## Results

The output is that of the C code, bit for bit, except where the C code overflows
([`compare.c`](compare.c)):

- **The sums.** `sum` and `accum` are 32 bits wide, and a loud signal passes
  them. With full-scale random samples (±32767), single output samples jump to
  the opposite full scale. With 64-bit sums the C code gives what libq gives.
- **The position in the sinc table.** It is shifted left by 15 in 32 bits, which
  overflows when the reduced output rate passes 65535. A 1 kHz tone from 44101
  to 96000 Hz has a signal to noise ratio of 6 dB; with libq it has 86 dB.
- For a reduced output rate from 32768 to 65535 the C code rounds that position
  with a 16-bit half that does not fit. The output differs by up to 3 of 32767.

**Speed** (x86-64 with AVX2, GCC 16, per output sample):

| Rates, quality | C | libq |
|---|---|---|
| 44100 → 48000, 4 | 63 ns | 52 ns |
| 44100 → 48000, 10 | 228 ns | 159 ns |
| 48000 → 16000, 4 | 5 ns | 22 ns |
| 48000 → 16000, 10 | 17 ns | 85 ns |

A ratio that needs no interpolation is slower: its sum is 64 bits wide here. The
C code with a 64-bit sum takes about the same.

## Run

It needs a libq newer than 0.15.0; [`CMakeLists.txt`](CMakeLists.txt) names the commit.

```bash
cmake -B build -S libq -DCMAKE_C_COMPILER=gcc-16 -DCMAKE_CXX_COMPILER=g++-16 \
      -DCMAKE_CXX_STANDARD=26 -DCMAKE_BUILD_TYPE=Release
cmake --build build && ctest --test-dir build -V
build/compare time
```
