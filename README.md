# Ray Tracer in C++

A path-traced renderer written from scratch in C++ with no external
graphics libraries. Built following the "Ray Tracing in One Weekend" approach.

![Sample render](image.png)

## Features
- Ray–sphere intersection and recursive path tracing
- Materials: matte (Lambertian), metal (with adjustable fuzz), and glass (dielectric)
- Anti-aliasing via multi-sampling
- Gamma correction
- Positionable camera with field of view and depth-of-field (defocus blur)
- Procedurally generated scene of ~480 randomly placed spheres

## Build & Run
\`\`\`
clang++ -std=c++17 -O3 main.cpp -o raytracer
./raytracer > image.ppm
magick image.ppm image.png
\`\`\`

## Notes
The scene is generated randomly, so every render is unique. Resolution and
samples per pixel can be adjusted at the top of \`main()\`.
