# Engineering Sketch Pad (ESP)
User Manual:  
https://flexcompute.github.io/EngineeringSketchPad/EngSketchPad/ESP/ESP-help.html  
Valid CSM statements:  
https://flexcompute.github.io/EngineeringSketchPad/EngSketchPad/ESP/ESP-help.html#sec5.4

# Staging prebuild artifacts for commit

The artifacts should be build on a machine with an old enough version of glibc to cover expected deployments.

```
[edit download.sh and stage.sh to confirm versions]
./download.sh
./stage.sh
```
which rebuids libegads.so to resolve indirect OpenCASCADE libraries.
It sets the same `$ORIGIN:$ORIGIN/../lib` RPATH on `lib/libTK*` with `patchelf`, so they find each other wherever `lib/` is copied.
It also stages the OpenCASCADE headers that match `lib/libTK*` in `include/opencascade`;
CMake exposes them, with `lib/` as the link directory, as the `opencascade` target.
Commit new, removed, and modfied files.

Create an annotated tag for use in compute FetchContent
```
git tag -a espMajor.espMinor.bugFix -m "Why this version is needed"
git push --tags
```
