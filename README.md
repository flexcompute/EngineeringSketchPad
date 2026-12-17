# Engineering Sketch Pad (ESP)
User Manual:  
https://flexcompute.github.io/EngineeringSketchPad/EngSketchPad/ESP/ESP-help.html  
Valid CSM statements:  
https://flexcompute.github.io/EngineeringSketchPad/EngSketchPad/ESP/ESP-help.html#sec5.4

# Releasing a new ESP version

Compute fetches ESP as a release tarball from this repository. Built libraries are not committed: `.gitignore` excludes `lib/*.so`.

1. Set the ESP version (the default argument of `download.sh`, for example `130`) and the OpenCASCADE version (`CASREV` in `stage.sh`). Add any source patches for the new version to `download.sh`.
2. Optionally check the build locally with `./download.sh && ./stage.sh`. `stage.sh` rebuilds `libegads`, `libcaps` and `libocsm` with the RPATH `$ORIGIN:$ORIGIN/../lib`, sets the same RPATH on MIT's `libTK*` with `patchelf` 0.19 or newer (`pip install patchelf==0.19.3.0`), and stages the matching OpenCASCADE headers in `include/opencascade`. CMake exposes the headers, with `lib/` as the link directory, as the `opencascade` target.
3. Push the branch and open a pull request.
4. Run the Build and Release workflow on the branch with a new tag:
   ```
   gh workflow run build_and_release.yml --ref <branch> -f tag=<tag>
   ```
   For a test build, use a tag such as `1.30.0-test4` and add `-f prerelease=true`, so the release does not become Latest. Leave it off for the final release.
5. In compute, set the `egads` URL and `URL_HASH SHA256` in `src/cmake/ComputeDependencies.cmake` to the new tarball (`sha256sum EngineeringSketchPad-<tag>.tar.gz`).

## Library search path

MIT ships `libTK*` with no RPATH or RUNPATH. `stage.sh` gives them `$ORIGIN:$ORIGIN/../lib`, so they find each other wherever `lib/` is copied, and consumers need no RPATH of their own for them.

`stage.sh` requires `patchelf` 0.19 or newer; the workflow pins 0.19.3. On MIT's 8.0.1 `libTK*` (GCC 15), EPEL 8's 0.12 (release `1.30.0-test2`) and Ubuntu 24.04's 0.18 produced libraries that crash every program at startup, while `readelf` and `ldd` showed nothing wrong. The workflow's verifyInclude step runs a program against the staged libraries for this reason.

## Testing in compute

A pull request in compute that changes the ESP pin runs compute's ESP testbed. `src/testbed/esp/README.md` in compute describes it and how to update its expected results.
