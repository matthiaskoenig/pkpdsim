# Third-party notices

The code of sbmlsim-core is MIT licensed (`LICENSE`), and its packages (the crates, the python package and the npm package) declare that license, `MIT`; the crate `sbmlsim-sparse-lu` declares `MIT AND BSD-3-Clause` for its port of AMD (below). The third-party code which their builds contain keeps its own licenses, listed here with their notices and texts; the wheel and the npm package carry this file because those licenses ask a binary distribution to reproduce them. `engine.wasm`, which `sbmlsim-host` and the command line `sbmlsim-core` embed and `sbmlsim-core runtime -o DIR` writes (with this file next to it), is built from the crate `sbmlsim-csolvers`, which compiles and statically links SUNDIALS from `third_party`, and the crate `sbmlsim-sparse-lu`, which contains a port of AMD to Rust:

| Library | Version | Source and commit | License |
|---|---|---|---|
| SUNDIALS (CVODES, IDA and their vectors, matrices and linear solvers) | 7.9.0 | the submodule `third_party/sundials`, tag v7.9.0, commit 312fc0f3684f27209ca9dc9249d194436eb41a7a | BSD-3-Clause |
| AMD (SuiteSparse) | 3.3.4 | `crates/sparse-lu/src/amd.rs`, ported to Rust from the files of SuiteSparse tag v7.14.1, commit e202a5bcef55f5a780c26830ebd6ff13af193baf | BSD-3-Clause |

`crates/sparse-lu/src/amd.rs` is a port to Rust of the `int32_t` variant of AMD at that commit (`amd_order`, `amd_valid`, `amd_preprocess`, `amd_aat`, `amd_1`, `amd_2`, `amd_postorder` and `amd_post_tree` of `AMD/Source`, with the default settings of `amd_defaults.c`), which gives the permutations of the C bit for bit. It carries the copyright notice and the license of AMD at its head, and `crates/sparse-lu/LICENSE-AMD` is `AMD/Doc/License.txt` of SuiteSparse at that commit. No file of SuiteSparse is in the repository. The rest of the sparse direct linear solver of the integrators, the crate `sbmlsim-sparse-lu`, is MIT licensed, the license of sbmlsim-core.

SUNDIALS is compiled with modifications, all in `crates/csolvers/build.rs`, which copies the sources at build time and patches the copies: in `cvodes.c` and `ida.c` the secant of their root finding (`cvRootfind`, `IDARootfind`) takes the ratio of the root functions first where the product of the width of its bracket and a root function underflows (`ROOTFIND_PATCH`), and their automatic initial step estimated over the segment up to its stop time instead of up to the first output time (`INITIAL_STEP_PATCH`, `IDA_INITIAL_STEP_PATCH`); in `cvodes.c` the floors of the weights of the forward sensitivities (`SENSITIVITY_WEIGHTS_PATCH`), and, without changing a bit of a result, the prediction in one pass over the Nordsieck array (`PREDICT_PATCH`) and the weights of a vector of absolute tolerances in two passes (`WEIGHTS_PATCH`); in `cvodes_nls.c` the residual of the Newton iteration in one pass (`RESIDUAL_PATCH`, also bit for bit). Every source includes the `pow` of mathlib first (`sbmlsim_pow.h`). Every other source is the one of the submodule.

So `engine.wasm` contains code under BSD-3-Clause next to the MIT code of sbmlsim-core, and so does every build which contains it: the crates `sbmlsim-csolvers`, which compiles SUNDIALS, and `sbmlsim-sparse-lu`, which contains the port of AMD, the crates `sbmlsim-host` and `sbmlsim-cli`, which embed `engine.wasm`, the JavaScript package, whose runtime is `engine.wasm`, and the python wheel, which links the native engine and embeds the modules. A native build which links `sbmlsim-csolvers` (the native engine, its tests) contains both as well, and one which links `sbmlsim-sparse-lu` alone (the C target of a model, `sbmlsim-c`) contains AMD.

`plot.wasm` (the crate `sbmlsim-plot-wasm`, the renderer of the figures of sbmlsim) contains the crate charton 0.9.2 (Apache-2.0) and permissive crates whose Apache-2.0 or MIT option is used (section Figures below); `sbmlsim-host`, `sbmlsim-cli`, the JavaScript package and the wheel carry it. The python package also links the crate `sbmlsim-plot` natively with its feature `png` (resvg and the crates of the section PNG of the figures, among them tiny-skia under BSD-3-Clause, arrayref under BSD-2-Clause, slotmap, foldhash and zlib-rs under Zlib, yoke, zerofrom and the Unicode data of harfrust under Unicode-3.0) and embeds the fonts Inter, Noto Sans Mono and Noto Sans Math (OFL-1.1); this file, which the wheel carries, has every one of these license texts.

Also compiled into the modules, under permissive licenses whose texts are in their sources: the Rust standard library (MIT OR Apache-2.0); in `engine.wasm` the crates serde, serde_json, itoa, rand_core, rand_pcg and thiserror (MIT OR Apache-2.0), memchr (Unlicense OR MIT) and zmij (MIT), and wasi-libc, which the Rust target wasm32-wasip1 links (Apache-2.0 WITH LLVM-exception OR Apache-2.0 OR MIT, with parts of musl under MIT; the C of the solvers is compiled against the sysroot of wasi-sdk 34); in `mathlib.wasm` the crate libm (MIT); in `plot.wasm` (the crate `sbmlsim-plot-wasm`, the renderer of the figures in a page, built for wasm32-wasip1) the crate charton 0.9.2 and the crates of its tree without the feature `png` which the section Figures below lists and uses under the Apache License 2.0 (ahash, csscolorparser, deranged, num-conv, powerfmt, time, time-core and web-sys), the crates getrandom, wasm-bindgen, wasm-bindgen-shared, js-sys, futures-core, futures-task, futures-util, pin-project-lite, once_cell, cfg-if, num-traits, serde, serde_core, serde_json, serde_path_to_error, itoa and thiserror (MIT OR Apache-2.0), zerocopy (BSD-2-Clause OR Apache-2.0 OR MIT), memchr (Unlicense OR MIT), libm, zmij and slab (MIT), and wasi-libc as in `engine.wasm`. `model.wasm` contains no third-party code.

`mathlib.wasm` and the crate `sbmlsim-mathlib` it is built from (which every native build of the compiler links for constant folding) also contain `exp`, `log` and `pow` of ARM optimized-routines (https://github.com/ARM-software/optimized-routines, commit 20859d3fd9e797dde592c489c8ef7d383f778620: `math/exp.c`, `math/log.c`, `math/pow.c` and their tables), ported to Rust in `crates/mathlib/src/arm`, and written from there as C into the C of a native model (`sbmlsim-c`) and into the solvers (`sbmlsim-csolvers`, its `pow`). optimized-routines is under `MIT OR Apache-2.0 WITH LLVM-exception` and is used here under the MIT License, whose text is below.

The C target of a native model (`sbmlsim-c`, which the python extension and the command line link) writes the other functions of mathlib into the C of every model as well: `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `sinh`, `cosh`, `tanh`, `log1p`, `expm1`, `erf`, `erfc` and the `exp` and `log` they call, the code of the crate libm 0.2.16 (MIT, https://github.com/rust-lang/compiler-builtins, the port of musl, MIT, which has them from FreeBSD msun, the fdlibm of Sun Microsystems) written back into C in `crates/mathlib/src/libm_c.rs`. The notice of fdlibm, which that source and the C of every model carry, is below.

The extension module of the python package (`sbmlsim_core._core`, the crate `sbmlsim-python`) additionally links mimalloc 2.3.2 statically on every target but macOS, where it allocates through the system allocator and the wheel links none, because two extension modules which each link a copy of mimalloc claim the same two fixed slots of the pthread TLS block there (the allocator of the extension, `crates/python/src/lib.rs`, where the long version is; `sbmlsim_core.__allocator__` reports which of the two a build is). Its C sources are vendored in the crate `libmimalloc-sys` 0.1.49, which compiles them with `cc`; mimalloc is under the MIT License (Microsoft Corporation, Daan Leijen) and the crate which wraps it under the MIT License (Octavian Oncescu), both texts below, which the wheels carry whether or not their platform links it. Nothing else carries mimalloc: it is in no wasm module, in no other crate, in no package of the JavaScript host and in no wheel for macOS.

The parameter fit (`sbmlsim-fit`, which the command line and the Python extension link) links the non-compartmental analysis of pkpdutils, the crates `pkpdutils-core`, `pkpdutils-abi` and `pkpdutils-units` 0.7.1 (https://github.com/matthiaskoenig/pkpdutils-core, MIT, Matthias König, the license of this repository) and `bitflags` (MIT OR Apache-2.0); `compiler.wasm` carries them for the fit of a page (below).

The global sensitivity analysis (`sbmlsim-sensitivity`, which the Python extension links) carries the direction numbers of the Sobol' sequence of Joe and Kuo, the first 2048 dimensions of `new-joe-kuo-6.21201` (https://web.maths.unsw.edu.au/~fkuo/sobol/, `crates/sensitivity/data/new-joe-kuo-6.2048`), under BSD-3-Clause (Copyright (c) 2008, Frances Y. Kuo and Stephen Joe), whose text is below, and links the crate libm (MIT); it is in no wasm module and in no package of the JavaScript host.

The native Wasmtime hosts (`sbmlsim-host` with its feature `wasm-runtime`, and the command line, both built from source; the python extension does not link wasmtime) also link Zstandard 1.6.0 for the persistent compilation cache, through `zstd` 0.14.5, `zstd-safe` 8.4.0 and `zstd-sys` 2.2.0. Zstandard and these Rust wrappers are used under BSD-3-Clause; their license texts are below. The cache of wasmtime 51 finds its directory with `directories` 6.0.0 and `dirs-sys` 0.5.0 (MIT OR Apache-2.0), which link `option-ext` 0.2.0 (MPL-2.0, https://github.com/soc/option-ext, whose source is the published crate). These cache dependencies are in no wheel, no Wasm module and no package of the JavaScript host.

The portable equation generator (`compiler.wasm` and the native extension) also links
MiniJinja and minijinja-contrib (Apache-2.0), roxmltree (MIT OR Apache-2.0),
indexmap and regex (MIT OR Apache-2.0), sha1 and its digest dependencies
(MIT OR Apache-2.0), and their permissive dependencies. The fit of a PEtab problem in
`compiler.wasm` (the feature `fit` of `sbmlsim-wasm`) links basin, rand, rand_core,
rand_chacha, rand_distr, ppv-lite86, num-traits and bitflags (MIT OR Apache-2.0), zerocopy
(BSD-2-Clause OR Apache-2.0 OR MIT) and pkpdutils-core with pkpdutils-abi and
pkpdutils-units (MIT, Matthias König), whose MIT option is used. The lossless document
model, reader, equation analysis and source templates moved from sbml4humans-core
and sbmlode (MIT, Matthias König). The historical generated files in `testdata/ode`
are migration oracles, not runtime dependencies.

## License texts

The texts below are copied verbatim from the files of the submodule, of the crates or of the repositories named in their headings.

### SUNDIALS: `third_party/sundials/LICENSE`

```text
BSD 3-Clause License

Copyright (c) 2025-2026, Lawrence Livermore National Security, University of Maryland Baltimore County, and the SUNDIALS contributors.
Copyright (c) 2013-2025, Lawrence Livermore National Security and Southern Methodist University.
Copyright (c) 2002-2013, Lawrence Livermore National Security.
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.

* Neither the name of the copyright holder nor the names of its
  contributors may be used to endorse or promote products derived from
  this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

### SUNDIALS: `third_party/sundials/NOTICE`

```text
This work was produced under the auspices of the U.S. Department of
Energy by Lawrence Livermore National Laboratory under Contract
DE-AC52-07NA27344.

This work was prepared as an account of work sponsored by an agency of
the United States Government. Neither the United States Government nor
Lawrence Livermore National Security, LLC, nor any of their employees
makes any warranty, expressed or implied, or assumes any legal liability
or responsibility for the accuracy, completeness, or usefulness of any
information, apparatus, product, or process disclosed, or represents that
its use would not infringe privately owned rights.

Reference herein to any specific commercial product, process, or service
by trade name, trademark, manufacturer, or otherwise does not necessarily
constitute or imply its endorsement, recommendation, or favoring by the
United States Government or Lawrence Livermore National Security, LLC.

The views and opinions of authors expressed herein do not necessarily
state or reflect those of the United States Government or Lawrence
Livermore National Security, LLC, and shall not be used for advertising
or product endorsement purposes.
```

### AMD: `crates/sparse-lu/LICENSE-AMD`

```text
AMD, Copyright (c), 1996-2022, Timothy A. Davis,
Patrick R. Amestoy, and Iain S. Duff.  All Rights Reserved.

Availability:

    http://www.suitesparse.com

-------------------------------------------------------------------------------
AMD License: BSD 3-clause:
-------------------------------------------------------------------------------

    Redistribution and use in source and binary forms, with or without
    modification, are permitted provided that the following conditions are met:
        * Redistributions of source code must retain the above copyright
          notice, this list of conditions and the following disclaimer.
        * Redistributions in binary form must reproduce the above copyright
          notice, this list of conditions and the following disclaimer in the
          documentation and/or other materials provided with the distribution.
        * Neither the name of the organizations to which the authors are
          affiliated, nor the names of its contributors may be used to endorse
          or promote products derived from this software without specific prior
          written permission.

    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
    AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
    IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
    ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS BE LIABLE FOR ANY
    DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
    (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
    SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
    CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
    LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
    OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
    DAMAGE.
```

### ARM optimized-routines: `LICENSE` (its MIT License part) at commit 20859d3fd9e797dde592c489c8ef7d383f778620

```text
MIT License
-----------

Copyright (c) 1999-2022, Arm Limited.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### fdlibm (Sun Microsystems): the notice of the sources of libm 0.2.16 (`src/math/sin.rs` and the others), from FreeBSD msun

```text
Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.

Developed at SunPro, a Sun Microsystems, Inc. business.
Permission to use, copy, modify, and distribute this
software is freely granted, provided that this notice
is preserved.
```

### libm: `LICENSE.txt` (its MIT License part) of the crate libm 0.2.16

```text
rust-lang/libm as a whole is available for use under the MIT license:

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### The direction numbers of Joe and Kuo: `crates/sensitivity/data/LICENSE-joe-kuo`

```text
Copyright (c) 2008, Frances Y. Kuo and Stephen Joe
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

    * Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.

    * Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in the
      documentation and/or other materials provided with the distribution.

    * Neither the names of the copyright holders nor the names of the
      University of New South Wales and the University of Waikato
      and its contributors may be used to endorse or promote products derived
      from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS ``AS IS'' AND ANY
EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS BE LIABLE FOR ANY
DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

### mimalloc: `c_src/mimalloc/v2/LICENSE` of the crate libmimalloc-sys 0.1.49

```text
MIT License

Copyright (c) 2018-2025 Microsoft Corporation, Daan Leijen

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### libmimalloc-sys: `LICENSE.txt` of the crate libmimalloc-sys 0.1.49

```text
Copyright 2019 Octavian Oncescu

Permission is hereby granted, free of charge, to any
person obtaining a copy of this software and associated
documentation files (the "Software"), to deal in the
Software without restriction, including without
limitation the rights to use, copy, modify, merge,
publish, distribute, sublicense, and/or sell copies of
the Software, and to permit persons to whom the Software
is furnished to do so, subject to the following
conditions:

The above copyright notice and this permission notice
shall be included in all copies or substantial portions
of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF
ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED
TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT
SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR
IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
DEALINGS IN THE SOFTWARE.
```

### Zstandard 1.6.0: `zstd/LICENSE` of the crate zstd-sys 2.2.0

```text
BSD License

For Zstandard software

Copyright (c) Meta Platforms, Inc. and affiliates. All rights reserved.

Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:

 * Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

 * Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

 * Neither the name Facebook, nor Meta, nor the names of its contributors may
   be used to endorse or promote products derived from this software without
   specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

### Rust wrappers zstd 0.14.5, zstd-safe 8.4.0 and zstd-sys 2.2.0: `LICENSE`

```text
BSD 3-Clause License

Copyright (c) 2026, Alexandre Bury

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## Figures (`crates/plot`, the crate `sbmlsim-plot`)

The crate `sbmlsim-plot` renders the figures of sbmlsim to SVG on top of the crate charton 0.9.2 (Apache-2.0, Jiawen Wang), which is a dependency of every build of the crate, wasm included. Every crate the lock gained with it which offers the Apache License 2.0 (`MIT OR Apache-2.0`, `Apache-2.0 OR MIT`, `MIT/Apache-2.0`, and with Zlib or 0BSD as a further choice) is used under the Apache License 2.0, whose full text is below, and none of these crates ships a NOTICE file (Apache-2.0 section 4(d) has nothing to reproduce). These crates are ahash 0.8.17, base64 0.23.1, csscolorparser 0.8.4, deranged 0.5.9, num-conv 0.2.2, powerfmt 0.2.1, roxmltree 0.21.3, siphasher 1.0.5, time 0.3.55, time-core 0.1.9, time-macros 0.2.32, uncased 0.9.10 and web-sys 0.3.107, charton itself, and the crates of the table of the feature `png` below. The crates phf, phf_generator, phf_macros and phf_shared 0.13.1 are under MIT only (Copyright (c) 2014-2022 Steven Fackler, Yuki Okushi), with the text of the MIT License below.

Every crate compiled into `plot.wasm` (`cargo tree -p sbmlsim-plot-wasm --target wasm32-wasip1 -e normal`, without the procedural macros, which run at build time and are no part of the module):

| Crate | Version | License | Used under |
|---|---|---|---|
| charton | 0.9.2 | Apache-2.0 | Apache-2.0, text below |
| ahash, csscolorparser, deranged, num-conv, powerfmt, time, time-core, web-sys | 0.8.17, 0.8.4, 0.5.9, 0.2.2, 0.2.1, 0.3.55, 0.1.9, 0.3.107 | MIT OR Apache-2.0 | Apache-2.0, text below |
| cfg-if, futures-core, futures-task, futures-util, getrandom, itoa, js-sys, num-traits, once_cell, serde, serde_core, serde_json, serde_path_to_error, thiserror, wasm-bindgen, wasm-bindgen-shared | 1.0.5, 0.3.34, 0.3.34, 0.3.34, 0.4.4, 1.0.19, 0.3.107, 0.2.19, 1.21.4, 1.0.230, 1.0.230, 1.0.157, 0.1.20, 2.0.21, 0.2.130, 0.2.130 | MIT OR Apache-2.0 | MIT, text in its sources |
| pin-project-lite | 0.2.19 | Apache-2.0 OR MIT | MIT, text in its sources |
| zerocopy | 0.8.66 | BSD-2-Clause OR Apache-2.0 OR MIT | MIT, text in its sources |
| memchr | 2.8.4 | Unlicense OR MIT | MIT, text in its sources |
| libm, slab, zmij | 0.2.16, 0.4.12, 1.0.23 | MIT | MIT, text in its sources |
| the Rust standard library, wasi-libc | the toolchain | MIT OR Apache-2.0; Apache-2.0 WITH LLVM-exception OR Apache-2.0 OR MIT | MIT, as in `engine.wasm` |

The procedural macros of the tree, thiserror-impl 2.0.21, time-macros 0.2.32, serde_derive 1.0.230 and wasm-bindgen-macro 0.2.130 with proc-macro2, quote, syn, unicode-ident, bumpalo and wasm-bindgen-macro-support, generate code at build time and are not compiled into the module.

### Apache License 2.0 (charton 0.9.2): `LICENSE` of the crate charton 0.9.2

```text
                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
```

## PNG of the figures (`crates/plot`, feature `png`)

The feature `png` of the crate `sbmlsim-plot` (native builds only, never in a wasm module and never in `engine.wasm`) rasterizes the SVG of a figure with resvg and the crates below, which the feature adds to the build of the crate (`cargo tree -p sbmlsim-plot --features png -e normal,no-proc-macro`, against the build without it; procedural macros generate code at build time and are not compiled in).

| Crate | Version | License used | Notice |
|---|---|---|---|
| resvg, usvg, kurbo, simplecss, svgtypes, fearless_simd, filtra, filtra_core, filtra_kernels, filtra_types | 0.51.0, 0.51.0, 0.13.1, 0.2.2, 0.16.2, 1.3.0, 0.1.1, 0.1.1, 0.1.1, 0.1.1 | Apache-2.0 (of `Apache-2.0 OR MIT`) | |
| adler2, arrayvec, base64, bitflags, bytemuck, crc32fast, data-url, fdeflate, flate2, font-types, log, miniz_oxide (0.8.9 and 0.9.1), png, polycool, read-fonts, roxmltree, siphasher, skrifa, smallvec, stable_deref_trait, tinyvec, unicode-bidi, unicode-script, unicode-vo | 2.0.1, 0.7.9, 0.23.1, 2.13.2, 1.25.2, 1.5.6, 0.3.2, 0.3.7, 1.1.11, 0.12.7, 0.4.35, 0.8.9 and 0.9.1, 0.18.1, 0.4.0, 0.47.0, 0.21.3, 1.0.5, 0.50.0, 1.16.6, 1.2.1, 1.13.3, 0.3.18, 0.5.9, 0.1.0 | Apache-2.0 (of a dual or triple license) | |
| gif, image-webp, quick-error, weezl, zune-core, zune-jpeg | 0.14.2, 0.2.5, 2.0.1, 0.1.12, 0.5.4, 0.5.15 | Apache-2.0 (of a dual or triple license; the raster images of resvg, which draw the PNG of an image element, since 0.34.0) | |
| tiny-skia, tiny-skia-path | 0.12.0 | BSD-3-Clause | Copyright (c) 2011 Google Inc., (c) 2020 Yevhenii Reizner |
| arrayref | 0.3.9 | BSD-2-Clause | Copyright (c) 2015 David Roundy |
| byteorder-lite | 0.1.0 | MIT (of `Unlicense OR MIT`) | Copyright (c) 2015 Andrew Gallant |
| color_quant | 1.1.0 | MIT | Copyright (c) 2016 PistonDevelopers |
| fontdb | 0.24.0 | MIT | Copyright (c) 2020 Yevhenii Reizner |
| harfrust | 0.16.2 | MIT, its Unicode data under Unicode-3.0 (`LICENSE-UNICODE`, the text of the Unicode License v3 below) | Copyright (c) HarfBuzz developers, (c) 2020 Yevhenii Reizner; Copyright (c) 1991-2026 Unicode, Inc. |
| float-cmp | 0.9.0 | MIT | Copyright (c) 2014-2020 Optimal Computing (NZ) Ltd |
| imagesize | 0.15.0 | MIT | Copyright (c) 2017 Maiddog |
| pico-args | 0.5.0 | MIT | Copyright (c) 2019 Yevhenii Reizner |
| rgb | 0.8.53 | MIT | Copyright (c) 2019 Kornel |
| strict-num | 0.1.1 | MIT | Copyright (c) 2022 Yevhenii Reizner |
| simd-adler32 | 0.3.10 | MIT | Copyright (c) 2021 Marvin Countryman |
| xmlwriter | 0.1.0 | MIT | Copyright (c) 2019 Reizner Evgeniy |
| slotmap | 1.1.1 | Zlib | Copyright (c) 2021 Orson Peters |
| foldhash | 0.2.0 | Zlib | Copyright (c) 2024 Orson Peters, the text of the Zlib License below |
| zlib-rs | 0.6.9 | Zlib | (C) 2024 Trifecta Tech Foundation, the text of the Zlib License below |
| yoke, zerofrom | 0.8.4, 0.1.8 | Unicode-3.0 | Copyright (c) 2020-2024 Unicode, Inc. |

The PNG is drawn with the font Inter 4.001, which the binary embeds: `crates/plot/fonts/Inter-Regular.ttf` is the copy of Inter 4.001 which the crate charton 0.9.2 ships (`assets/fonts/Inter-Regular.ttf`) and `crates/plot/fonts/Inter-Bold.ttf` is of the release v4.1 of https://github.com/rsms/inter (font version 4.001). Inter is under the SIL Open Font License 1.1, whose text is `crates/plot/fonts/LICENSE` and is copied below.

Since 0.31.1 the binary also embeds subsets of Noto Sans Mono 2.006 (Regular and Bold, `crates/plot/fonts/NotoSansMono-Regular.ttf` and `NotoSansMono-Bold.ttf`, the monospace text of a figure) and of Noto Sans Math 2.001 (`crates/plot/fonts/NotoSansMath-Regular.ttf`, the arrows and the mathematical operators Inter has not), written by `crates/plot/fonts/subset.py` from the fonts of https://github.com/notofonts. They are under the SIL Open Font License 1.1 as well, with the notice `crates/plot/fonts/LICENSE-Noto`, copied below.

### Inter: `crates/plot/fonts/LICENSE`

```text
Copyright (c) 2016 The Inter Project Authors (https://github.com/rsms/inter)

This Font Software is licensed under the SIL Open Font License, Version 1.1.
This license is copied below, and is also available with a FAQ at:
http://scripts.sil.org/OFL

-----------------------------------------------------------
SIL OPEN FONT LICENSE Version 1.1 - 26 February 2007
-----------------------------------------------------------

PREAMBLE
The goals of the Open Font License (OFL) are to stimulate worldwide
development of collaborative font projects, to support the font creation
efforts of academic and linguistic communities, and to provide a free and
open framework in which fonts may be shared and improved in partnership
with others.

The OFL allows the licensed fonts to be used, studied, modified and
redistributed freely as long as they are not sold by themselves. The
fonts, including any derivative works, can be bundled, embedded,
redistributed and/or sold with any software provided that any reserved
names are not used by derivative works. The fonts and derivatives,
however, cannot be released under any other type of license. The
requirement for fonts to remain under this license does not apply
to any document created using the fonts or their derivatives.

DEFINITIONS
"Font Software" refers to the set of files released by the Copyright
Holder(s) under this license and clearly marked as such. This may
include source files, build scripts and documentation.

"Reserved Font Name" refers to any names specified as such after the
copyright statement(s).

"Original Version" refers to the collection of Font Software components as
distributed by the Copyright Holder(s).

"Modified Version" refers to any derivative made by adding to, deleting,
or substituting -- in part or in whole -- any of the components of the
Original Version, by changing formats or by porting the Font Software to a
new environment.

"Author" refers to any designer, engineer, programmer, technical
writer or other person who contributed to the Font Software.

PERMISSION AND CONDITIONS
Permission is hereby granted, free of charge, to any person obtaining
a copy of the Font Software, to use, study, copy, merge, embed, modify,
redistribute, and sell modified and unmodified copies of the Font
Software, subject to the following conditions:

1) Neither the Font Software nor any of its individual components,
in Original or Modified Versions, may be sold by itself.

2) Original or Modified Versions of the Font Software may be bundled,
redistributed and/or sold with any software, provided that each copy
contains the above copyright notice and this license. These can be
included either as stand-alone text files, human-readable headers or
in the appropriate machine-readable metadata fields within text or
binary files as long as those fields can be easily viewed by the user.

3) No Modified Version of the Font Software may use the Reserved Font
Name(s) unless explicit written permission is granted by the corresponding
Copyright Holder. This restriction only applies to the primary font name as
presented to the users.

4) The name(s) of the Copyright Holder(s) or the Author(s) of the Font
Software shall not be used to promote, endorse or advertise any
Modified Version, except to acknowledge the contribution(s) of the
Copyright Holder(s) and the Author(s) or with their explicit written
permission.

5) The Font Software, modified or unmodified, in part or in whole,
must be distributed entirely under this license, and must not be
distributed under any other license. The requirement for fonts to
remain under this license does not apply to any document created
using the Font Software.

TERMINATION
This license becomes null and void if any of the above conditions are
not met.

DISCLAIMER
THE FONT SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO ANY WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT
OF COPYRIGHT, PATENT, TRADEMARK, OR OTHER RIGHT. IN NO EVENT SHALL THE
COPYRIGHT HOLDER BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
INCLUDING ANY GENERAL, SPECIAL, INDIRECT, INCIDENTAL, OR CONSEQUENTIAL
DAMAGES, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
FROM, OUT OF THE USE OR INABILITY TO USE THE FONT SOFTWARE OR FROM
OTHER DEALINGS IN THE FONT SOFTWARE.
```

### Noto Sans Mono and Noto Sans Math: `crates/plot/fonts/LICENSE-Noto`

```text
Copyright 2015 Google LLC. All Rights Reserved. (Noto Sans Mono 2.006)
Copyright 2018 Google LLC. All Rights Reserved. (Noto Sans Math 2.001)
Copyright 2022 The Noto Project Authors (https://github.com/notofonts)

This Font Software is licensed under the SIL Open Font License, Version 1.1.
This license is copied below, and is also available with a FAQ at:
http://scripts.sil.org/OFL

-----------------------------------------------------------
SIL OPEN FONT LICENSE Version 1.1 - 26 February 2007
-----------------------------------------------------------

PREAMBLE
The goals of the Open Font License (OFL) are to stimulate worldwide
development of collaborative font projects, to support the font creation
efforts of academic and linguistic communities, and to provide a free and
open framework in which fonts may be shared and improved in partnership
with others.

The OFL allows the licensed fonts to be used, studied, modified and
redistributed freely as long as they are not sold by themselves. The
fonts, including any derivative works, can be bundled, embedded,
redistributed and/or sold with any software provided that any reserved
names are not used by derivative works. The fonts and derivatives,
however, cannot be released under any other type of license. The
requirement for fonts to remain under this license does not apply
to any document created using the fonts or their derivatives.

DEFINITIONS
"Font Software" refers to the set of files released by the Copyright
Holder(s) under this license and clearly marked as such. This may
include source files, build scripts and documentation.

"Reserved Font Name" refers to any names specified as such after the
copyright statement(s).

"Original Version" refers to the collection of Font Software components as
distributed by the Copyright Holder(s).

"Modified Version" refers to any derivative made by adding to, deleting,
or substituting -- in part or in whole -- any of the components of the
Original Version, by changing formats or by porting the Font Software to a
new environment.

"Author" refers to any designer, engineer, programmer, technical
writer or other person who contributed to the Font Software.

PERMISSION AND CONDITIONS
Permission is hereby granted, free of charge, to any person obtaining
a copy of the Font Software, to use, study, copy, merge, embed, modify,
redistribute, and sell modified and unmodified copies of the Font
Software, subject to the following conditions:

1) Neither the Font Software nor any of its individual components,
in Original or Modified Versions, may be sold by itself.

2) Original or Modified Versions of the Font Software may be bundled,
redistributed and/or sold with any software, provided that each copy
contains the above copyright notice and this license. These can be
included either as stand-alone text files, human-readable headers or
in the appropriate machine-readable metadata fields within text or
binary files as long as those fields can be easily viewed by the user.

3) No Modified Version of the Font Software may use the Reserved Font
Name(s) unless explicit written permission is granted by the corresponding
Copyright Holder. This restriction only applies to the primary font name as
presented to the users.

4) The name(s) of the Copyright Holder(s) or the Author(s) of the Font
Software shall not be used to promote, endorse or advertise any
Modified Version, except to acknowledge the contribution(s) of the
Copyright Holder(s) and the Author(s) or with their explicit written
permission.

5) The Font Software, modified or unmodified, in part or in whole,
must be distributed entirely under this license, and must not be
distributed under any other license. The requirement for fonts to
remain under this license does not apply to any document created
using the Font Software.

TERMINATION
This license becomes null and void if any of the above conditions are
not met.

DISCLAIMER
THE FONT SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO ANY WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT
OF COPYRIGHT, PATENT, TRADEMARK, OR OTHER RIGHT. IN NO EVENT SHALL THE
COPYRIGHT HOLDER BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
INCLUDING ANY GENERAL, SPECIAL, INDIRECT, INCIDENTAL, OR CONSEQUENTIAL
DAMAGES, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
FROM, OUT OF THE USE OR INABILITY TO USE THE FONT SOFTWARE OR FROM
OTHER DEALINGS IN THE FONT SOFTWARE.
```

### MIT License (phf and the crates of the table under MIT)

The license text is that of resvg (Copyright 2017 the Resvg Authors, the notice of resvg alone), with the copyright line of the crate in place of it.

```text
Copyright 2017 the Resvg Authors

Permission is hereby granted, free of charge, to any
person obtaining a copy of this software and associated
documentation files (the "Software"), to deal in the
Software without restriction, including without
limitation the rights to use, copy, modify, merge,
publish, distribute, sublicense, and/or sell copies of
the Software, and to permit persons to whom the Software
is furnished to do so, subject to the following
conditions:

The above copyright notice and this permission notice
shall be included in all copies or substantial portions
of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF
ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED
TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT
SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR
IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
DEALINGS IN THE SOFTWARE.
```

### tiny-skia: `LICENSE` of the crate tiny-skia 0.12.0

```text
Copyright (c) 2011 Google Inc. All rights reserved.
Copyright (c) 2020 Yevhenii Reizner All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

  * Redistributions of source code must retain the above copyright
    notice, this list of conditions and the following disclaimer.

  * Redistributions in binary form must reproduce the above copyright
    notice, this list of conditions and the following disclaimer in
    the documentation and/or other materials provided with the
    distribution.

  * Neither the name of the copyright holder nor the names of its
    contributors may be used to endorse or promote products derived
    from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

### arrayref: `LICENSE` of the crate arrayref 0.3.9

```text
Copyright (c) 2015 David Roundy <roundyd@physics.oregonstate.edu>
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

1. Redistributions of source code must retain the above copyright
   notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions and the following disclaimer in the
   documentation and/or other materials provided with the
   distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

### Zlib License (slotmap 1.1.1, foldhash 0.2.0 and zlib-rs 0.6.9): `LICENSE` of the crate slotmap 1.1.1

```text
Copyright (c) 2021 Orson Peters <orsonpeters@gmail.com>

This software is provided 'as-is', without any express or implied warranty. In
no event will the authors be held liable for any damages arising from the use of
this software.

Permission is granted to anyone to use this software for any purpose, including
commercial applications, and to alter it and redistribute it freely, subject to
the following restrictions:

 1. The origin of this software must not be misrepresented; you must not claim
    that you wrote the original software. If you use this software in a product,
    an acknowledgment in the product documentation would be appreciated but is
    not required.

 2. Altered source versions must be plainly marked as such, and must not be
    misrepresented as being the original software.

 3. This notice may not be removed or altered from any source distribution.
```

### Unicode License v3: `LICENSE` of the crate yoke 0.8.4

```text
UNICODE LICENSE V3

COPYRIGHT AND PERMISSION NOTICE

Copyright © 2020-2024 Unicode, Inc.

NOTICE TO USER: Carefully read the following legal agreement. BY
DOWNLOADING, INSTALLING, COPYING OR OTHERWISE USING DATA FILES, AND/OR
SOFTWARE, YOU UNEQUIVOCALLY ACCEPT, AND AGREE TO BE BOUND BY, ALL OF THE
TERMS AND CONDITIONS OF THIS AGREEMENT. IF YOU DO NOT AGREE, DO NOT
DOWNLOAD, INSTALL, COPY, DISTRIBUTE OR USE THE DATA FILES OR SOFTWARE.

Permission is hereby granted, free of charge, to any person obtaining a
copy of data files and any associated documentation (the "Data Files") or
software and any associated documentation (the "Software") to deal in the
Data Files or Software without restriction, including without limitation
the rights to use, copy, modify, merge, publish, distribute, and/or sell
copies of the Data Files or Software, and to permit persons to whom the
Data Files or Software are furnished to do so, provided that either (a)
this copyright and permission notice appear with all copies of the Data
Files or Software, or (b) this copyright and permission notice appear in
associated Documentation.

THE DATA FILES AND SOFTWARE ARE PROVIDED "AS IS", WITHOUT WARRANTY OF ANY
KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT OF
THIRD PARTY RIGHTS.

IN NO EVENT SHALL THE COPYRIGHT HOLDER OR HOLDERS INCLUDED IN THIS NOTICE
BE LIABLE FOR ANY CLAIM, OR ANY SPECIAL INDIRECT OR CONSEQUENTIAL DAMAGES,
OR ANY DAMAGES WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS,
WHETHER IN AN ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION,
ARISING OUT OF OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THE DATA
FILES OR SOFTWARE.

Except as contained in this notice, the name of a copyright holder shall
not be used in advertising or otherwise to promote the sale, use or other
dealings in these Data Files or Software without prior written
authorization of the copyright holder.

SPDX-License-Identifier: Unicode-3.0

—

Portions of ICU4X may have been adapted from ICU4C and/or ICU4J.
ICU 1.8.1 to ICU 57.1 © 1995-2016 International Business Machines Corporation and others.
```
