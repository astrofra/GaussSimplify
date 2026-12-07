# Appearance and projected coverage (Astrofra fork, 0.2.0)

This is a training-free CPU improvement, not a guarantee of lossless decimation.
Use `--metric appearance --opacity-mode coverage --prune-threshold 0` to enable
both changes. Keep the original SH degree while judging count reduction.
The ordinary CLI/API defaults remain `distance` and `legacy` opacity; HARFANG
explicitly selects the new combination for `gauss-simplify` cooking.

## What changed

1. **Correct greedy selection.** The old selector sorted only the first
   `max_pairs` edges, but continued into the unsorted tail when those edges
   shared endpoints. It could therefore pick expensive fusions before cheaper
   disjoint pairs. The full finite edge set is now sorted, with edge-index tie
   breaking. The distance mode includes this correction.
2. **Appearance ranking.** A size-regularized Bhattacharyya distance scores
   center displacement, covariance shape and orientation. It is combined with
   squared opacity difference and spherical-mean RGB coefficient error. All
   retained orthonormal real SH coefficients contribute, including DC:
   `mean RGB error = sum((SH_i - SH_j)^2) / (12*pi)` before color clamping.
   The relative appearance weight defaults to 4. Pair importance uses squared
   alpha and RMS projected ellipse area; thin surfaces are not treated as
   negligible merely because their volume is small. This is a ranking heuristic,
   not a bound on rendered image error. kNN candidate generation is still spatial.
3. **Projected coverage fitting.** After moment matching, fit the replacement's
   opacity and uniform scale against
   `alpha_i*g_i + alpha_j*g_j - alpha_i*alpha_j*g_i*g_j`. Gaussian product
   integrals are analytic in seven orthographic projections (three axes plus
   four diagonals). For each scale multiplier in `{0.8,1,1.1,1.25,1.5,2}`, solve
   the scalar least-squares opacity and select the lowest summed error. Opacity
   stays in `[1e-6,1-1e-6]`; no HDR/out-of-range opacity representation is required.
   This replaces the old probabilistic-OR peak rule only when requested.
4. **Robust neighbors.** Per-thread query buffers are sized to k instead of
   overflowing above 63 neighbors. Self-exclusion tests the index explicitly,
   including when multiple splats have the same center.

The weighted position/covariance and SH averaging remain inherited from upstream.
Changing covariance eigenvectors or fitted scale does not rotate the SH basis.
Relative covariance regularization uses double precision for the new score/fit.
The existing merge covariance floor and mass weighting are unchanged.

## Saari measurements

Measured on macOS ARM64/Metal, 2026-12-07, against upstream
`ef09e73907df959767902fd2d2b7a2e5a49c59a8`. Input: original 1,307,339-splat Saari SPZ,
SHA-256 `34b352905666508d92d19f5d97b7168588985177bb7992792c0d89f22bc77739`.
Both reducers use k=16, prune=0 and SH3. Both outputs are rendered by HARFANG
with the same fixed source transform, AA flag, 1280x720 framebuffer, background,
256-pixel radius cap and float32 HGS storage. No scene lights/fog/tone mapping.

The table averages per-view RGB PSNR/SSIM over 12 fixed views. These views were
used during development; this is not a blind benchmark or temporal evaluation.
The round-trip control has 98.04 dB mean PSNR and approximately 1.0 SSIM.

| Retained splats | Upstream mean PSNR | New mean PSNR | New worst PSNR | Upstream mean SSIM | New mean SSIM |
|---:|---:|---:|---:|---:|---:|
| 1,048,576 | 33.22 dB | 49.82 dB | 43.05 dB | 0.9517 | 0.9947 |
| 653,670 | 29.74 dB | 38.21 dB | 30.79 dB | 0.9090 | 0.9627 |
| 250,000 | not measured | 33.75 dB | 27.22 dB | not measured | 0.9221 |
| 50,000 | 19.17 dB | 27.41 dB | 23.85 dB | 0.7661 | 0.8568 |
| 25,000 | not measured | 24.55 dB | 20.19 dB | not measured | 0.8323 |

New 653,670 beats upstream 1,048,576 on mean PSNR and mean SSIM. New 250,000 has
similar mean PSNR to upstream 1,048,576 but **lower SSIM and lower worst-view
PSNR**; those outputs must not be called visually equivalent. The 25,000 result
has better mean PSNR/SSIM than upstream 50,000, yet visibly loses detail versus
the original. Global scores cannot replace inspection of small silhouettes.

On this machine, the new full CLI conversions took about 5-8 seconds with eight
OpenMP threads and roughly 1.3-1.7 GiB peak RSS, depending on target. These include
SPZ reading and PLY writing, exclude HGS cooking/rendering, and are single runs,
not stable performance benchmarks. Larger fitted footprints can increase overdraw.

The HARFANG repository contains the reproducible capture/metric harness and full
measurement record in `specifications/GSPLAT_FORK_QUALITY.md` and
`specifications/GSPLAT_FORK_QUALITY_MEASUREMENTS.json`.

## Tests and limits

The native suite covers greedy conflicts and ties, DC/SH3 contrast, crossing thin
ellipsoids, opacity priority, scale-invariant ranking, large kNN neighborhoods,
and numerical alpha-image improvement, transparent partners and thin covariances.
The HARFANG cooking tests cover source provenance, AA, SH, normalization and
baked transforms. All 43 native tests pass. The 50,000-splat Saari PLY is
byte-identical with one and eight OpenMP threads on the tested machine.
Windows/D3D11 and WASM have not been qualified for these changes.

The fit sees a pair in isolation, not its surrounding occluders, perspective
projection, AA footprint or ordered directional RGB compositing. It preserves
neither every pixel nor every camera. Candidate support, source artifacts,
remaining volume-weighted moment matching, fixed covariance floor, and hard count
budgets still limit quality. Future work should add independent camera routes,
coverage/edge/temporal checks, render-guided optimization and a quality stop rule
that can retain more points rather than force a damaging target.
