# Engineering Sketch Pad (ESP)
User Manual:  
https://flexcompute.github.io/EngineeringSketchPad/EngSketchPad/ESP/ESP-help.html  
Valid CSM statements:  
https://flexcompute.github.io/EngineeringSketchPad/EngSketchPad/ESP/ESP-help.html#sec5.4

# Releasing a new ESP version

Compute fetches ESP as a release tarball from this repository. Built libraries are not committed: `.gitignore` excludes `lib/*.so`.

1. Set the ESP version (the default argument of `download.sh`, for example `130`) and the OpenCASCADE version (`CASREV` in `stage.sh`). Add any source patches for the new version to `download.sh`.
2. Optionally check the build locally with `./download.sh && ./stage.sh`. `stage.sh` rebuilds `libegads`, `libcaps` and `libocsm` with the RPATH `$ORIGIN:$ORIGIN/../lib`, copies MIT's `libTK*` unmodified, and stages the matching OpenCASCADE headers in `include/opencascade`. CMake exposes the headers, with `lib/` as the link directory, as the `opencascade` target.
3. Push the branch and open a pull request.
4. Run the Build and Release workflow on the branch with a new tag:
   ```
   gh workflow run build_and_release.yml --ref <branch> -f tag=<tag>
   ```
   For a test build, use a tag such as `1.30.0-test4` and add `-f prerelease=true`, so the release does not become Latest. Leave it off for the final release.

   The workflow builds in the `nvidia/cuda:12.4.1-devel-rockylinux8` container, whose glibc 2.28 is old enough for our deployments, and publishes `EngineeringSketchPad-<tag>.tar.gz` and `source_checksums_with_patches.csv` as release assets.
5. In compute, set the `egads` URL and `URL_HASH SHA256` in `src/cmake/ComputeDependencies.cmake` to the new tarball (`sha256sum EngineeringSketchPad-<tag>.tar.gz`).

## Library search path

MIT ships `libTK*` with no RPATH or RUNPATH, so they find each other only through the program that loads them. That program needs an RPATH, not a RUNPATH, that includes `lib/`: an RPATH also applies to the libraries' own dependencies. Compute links its OpenCASCADE targets with `-Wl,--disable-new-dtags` for this.

Do not rewrite `libTK*` with `patchelf`. In release `1.30.0-test2`, EPEL 8's `patchelf` 0.12 corrupted them: every program that loaded them crashed at startup, while `readelf` and `ldd` showed nothing wrong.

## Testing in compute

A pull request in compute that changes the ESP pin runs compute's ESP testbed. `src/testbed/esp/README.md` in compute describes it and how to update its expected results.
