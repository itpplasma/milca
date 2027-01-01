project: MILCA
summary: Multiphysics Integrated Laboratory for Certified Approximations
project_github: https://github.com/itpplasma/milca
license: MIT
src_dir: ./src
exclude_dir: ./src/generated
page_dir: ./doc
media_dir: ./build/doc-media
output_dir: ./build/doc
display: public
graph: true
search: true
fo_doc_examples: doc_solovev doc_spline_fourier

MILCA (Multiphysics Integrated Laboratory for Certified Approximations) is a
Fortran laboratory for plasma models, from MHD equilibria to kinetic
transport, with generated derivatives and error bounds.

Requirements: [getting started](page/user/getting-started.html).

```sh
cmake --preset cpu
cmake --build --preset cpu --target doc_solovev
./build/doc_solovev
```

```text
{!build/doc-media/doc_solovev.txt!}
```

Each row is the largest error at the mesh nodes of a fixed-boundary
Grad-Shafranov solution against the exact Solov'ev solution, for finite
elements of polynomial order 1 to 3 on meshes with triangles of area at most
`max_area`.

- [User guide](page/user/index.html): build, run, equilibrium models, inputs and outputs, benchmarks
- [Models in the browser](page/apps/index.html): limits of a tokamak discharge, operating map, scaling laws, without an installation
- [Developer guide](page/developer/index.html): tests, code layout, contribution rules
- [API reference](lists/modules.html): modules, types and procedures
