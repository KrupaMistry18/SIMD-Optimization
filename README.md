smallpt-simd (AVX2)

Minimal Monte-Carlo path tracer based on Kevin Beason’s smallpt, optimized to render 4 pixels per iteration with AVX2 while preserving image quality and scene setup.

Features

SIMD batching (x += 4) with Vec4 (__m256d lanes) for add/sub/mul/dot

OpenMP row-level parallelism (optional)

Portable RNG (mt19937_64) in place of POSIX erand48

Outputs PPM images identical in look to the baseline (up to MC noise)

Repository layout
.
├─ code/
│  ├─ original/        # smallpt_original.cpp  (portable/debug-friendly baseline)
│  └─ optimized/       # smallpt_simd.cpp      (AVX2 + batching)
└─ report.pdf          # assignment report (speedup, build steps, etc.)

Build

Use the same flags policy for both baseline and SIMD when comparing (either both with OpenMP or both without).

Linux (GCC/Clang, Intel):

# Original
g++ -O3 -march=native -ffast-math -fopenmp -o smallpt_original code/original/smallpt_original.cpp

# Optimized (AVX2)
g++ -O3 -march=native -mavx2 -mfma -ffast-math -fopenmp \
    -o smallpt_simd code/optimized/smallpt_simd.cpp


Windows (MinGW-w64):

rem Original
g++ -O3 -march=native -ffast-math -fopenmp -o smallpt_original.exe code\original\smallpt_original.cpp

rem Optimized (AVX2)
g++ -O3 -march=native -mavx2 -mfma -ffast-math -fopenmp ^
    -o smallpt_simd.exe code\optimized\smallpt_simd.cpp


macOS (Intel):

clang++ -O3 -march=native -ffast-math -fopenmp -o smallpt_original code/original/smallpt_original.cpp
clang++ -O3 -march=native -mavx2 -mfma -ffast-math -fopenmp -o smallpt_simd code/optimized/smallpt_simd.cpp

Run

The single CLI argument is samples-per-pixel ÷ 4 (smallpt convention):

./smallpt_original 256   # 64 spp
./smallpt_simd     256   # 64 spp, same workload


Outputs: image.ppm (original) or image_simd.ppm (optimized).

Notes

Ensure your CPU supports AVX2; otherwise remove -mavx2 -mfma or use the original.

For meaningful speedups and to satisfy “>10 s baseline,” increase SPP (e.g., 1024 → 256 spp) and/or resolution.

Original reference: Kevin Beason’s smallpt — https://github.com/lzn27/smallpt/blob/master/smallpt.cpp