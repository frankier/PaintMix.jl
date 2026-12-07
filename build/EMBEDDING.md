# Embedding a full-size payload in a trimmed library

Plan step 2 requires proving, before any expensive spectral work, that the
release-sized table pair survives `juliac --trim` and relocation. This is the
record of that experiment: what was built, what was measured, and what is
still not proven.

## Method

```sh
# 100 663 424 bytes: n = 256, 3 * 256^3 bytes per table, plus the 128-byte header
julia --project=build build/scripts/make_dummy_payload.jl full build/data/payload-full.pmx

julia --project=build build/compile.jl \
    --payload build/data/payload-full.pmx --out build/out-full

build/smoke/run.sh build/out-full build/data/payload-full.pmx
```

The dummy payload is deterministic and synthetic. It is a payload-shaped
object, not a model: its purpose is to exercise the size, the serialization,
and the loader.

The payload is embedded by `build/library.jl` reading it while the image is
built and constructing the model from it. There is no sidecar file, no
download, and no table path at run time.

## Results

Measured on x86-64 Linux, Julia 1.13.0, `juliac` 0.3.8, `trim = :safe`.

| Quantity | Value |
| --- | --- |
| Payload | 100 663 424 bytes (96 MiB of tables) |
| Payload generation | ~1.3 s |
| `juliac` image | 98.977 MiB |
| Linked `paintmix.so` | 98.006 MiB |
| Whole build (`compile.jl`, warm depot) | ~21 s |
| Model-info `grid_n` / id | match the payload file |
| Client checks (C / Python) | all pass, no failures |

The client checks are the load-bearing evidence. Trimming rewrites the image
and the loader relocates it, so the table bytes in memory are not the bytes
on disk in any naive sense. The clients do not compare raw bytes; they
recompute mixing, encoding, and decoding results and compare them against
values the Julia package computed from the payload file. Tables that the
loader mangled would change those results.

## One toolchain-cost finding, and how it was handled

`JuliaLibWrapping.build_library` always includes the entry file once, in an
unoptimized subprocess (`--compile=min -O0`), to collect `@api` metadata. Our
library has no `@api` functions, so that subprocess produces nothing — but it
still executed the top-level payload load. With full simplex validation that
cost **12 minutes 22 seconds** per build at n = 256, because the byte loop
runs interpreted.

The fix keeps validation where it belongs and keeps the embedded path cheap:

  * `compile.jl` validates the payload in an optimized process
    (`PaintMix.read_model`, which checks the simplex invariant) and prints
    the identity it validated.
  * `library.jl` then calls
    `PaintMix.PigmentModel(bytes; validate = false)`, which still
    performs every O(1) structural check — magic, version, dimensions,
    offsets in range, storage conventions — but skips the O(n^3) loop.
  * Table copies use `copyto!`, a `memmove` even when interpreted.

Build time went from 12m22s to 21s with no loss of verification: the check
moved from an interpreted subprocess into the driver.

## What this does and does not prove

Proven: a payload of the exact release size round-trips through `juliac
--trim`, links into a ~98 MiB shared library, loads without any external
file, and yields mixing, encoding, and decoding results that match the Julia
package in two foreign-language clients.

Not proven here: that the toolchain behaves the same on other platforms, with
a bundled runtime (`--bundle`), or on a machine without the depot that built
it. Step 7 covers the release matrix. The dummy payload is also not a
substitute for the production model: nothing here says anything about table
quality, only about transport.


## Historical promoted payload verification (rdyncall)

The production payload, model `f78bfa4fe793ca748d7647605cb37147`, was also
compiled and checked with Julia 1.13.3, JuliaC 0.3.10, JLWInterop 0.2.0 and
wrapping revision `4f21b6de6a61590bf8e59c9d6c88b4a62722e177`.
This was a non-bundled x86-64 Linux build on one compute CPU.

| Quantity | Value |
| --- | --- |
| Real payload | 100,663,424 bytes, n=256 |
| Compiled image | 98.874 MiB |
| Linked library | 98.057 MiB |
| Compilation / linking, excluding setup | 15.691 / 0.570 seconds |
| C checks | 1,781 passed |
| Python checks | 1,783 passed |
| R checks | 1,784 passed |
| Relocated clients without Julia on PATH | All three passed again |

The generated library and bindings are retained in ignored `build/out-release/`.
The [portable verification record](../precompute/results/followups/release-verification.toml)
contains the exact payload/library SHA-256 values and tool metadata. The
runtime's shared libraries are still required for this non-bundled build.
Bundling, a clean distribution image and other operating systems/architectures
remain separate release checks. `PAINTMIX_REQUIRE_R=1` makes missing R
coverage a failure; `smoke/relocate.sh` checks a separate copied output tree.

The current R wrapper uses a separate jlbind image and C/Python use released
JuliaLibWrapping. The counts and hashes above describe the previous toolchain;
see [README.md](README.md) for the current build and smoke commands.

## jlbind migration verification

Verified on x86-64 Linux with Julia 1.14.0-beta2, JuliaLibWrapping 0.3.3,
JuliaC 0.3.12 and jlbind revision
`ee34f06c6b2bc2cd54eb540afebd9562b9674532`:

| Check | Result |
| --- | --- |
| Tiny synthetic payload: C / Python / R | 1,781 / 1,783 / 1,824 passed |
| Promoted payload: C / Python / R | 1,781 / 1,783 / 1,824 passed |
| Relocated production libraries without Julia on PATH | All three clients passed |
| Rebuild a runtime bundle from the installed R source package | Passed outside the checkout |
| Relocated R bundle without Julia on PATH or a Julia loader path | 1,824 passed |
| R source package check | `R CMD check`: OK |
| Julia runtime tests | 6,274 passed |
| C/Python-only build with Julia 1.13.4 | 1,781 / 1,783 passed |

The production model is the same `f78bfa4fe793ca748d7647605cb37147` payload
as above. Both R precisions, empty batches, invalid inputs, Float32 overflow,
model identity, and input immutability are checked. Pointer and output-buffer
contracts continue to be tested through C/Python. Other platforms and a clean
distribution image remain release checks.
