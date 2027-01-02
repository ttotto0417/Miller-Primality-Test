# Third-Party Licenses

The source code authored for this project is licensed under the MIT License (see [`LICENSE`](LICENSE)).

Both source builds and prebuilt release distributions dynamically link the LGPLv3 shared libraries listed below in accordance with Section 4(d)(1) of the GNU Lesser General Public License v3.

---

## 1. GNU Multiple Precision Arithmetic Library (GMP)

- **Upstream Project**: https://gmplib.org/
- **Copyright**: Copyright 1991-2026 Free Software Foundation, Inc.
- **License**: Dual-licensed under the **GNU Lesser General Public License v3 (LGPL-3.0-or-later)** and the **GNU General Public License v2 (GPL-2.0-or-later)**.
- **Linking Method**: **Dynamic linking (shared library)** under the terms of **LGPLv3**.
  - Windows (`x86_64`): `libgmp-10.dll` (and `libgmpxx-4.dll` if required at runtime) resolved from the executable directory.
  - Linux (`x86_64`): `libgmp.so.10` (and `libgmpxx.so.4` if required at runtime) resolved via `$ORIGIN` RPATH/RUNPATH.
  - macOS (`arm64`): `libgmp.10.dylib` (and `libgmpxx.4.dylib` if required at runtime) resolved via `@executable_path`.

Because GMP is dynamically linked as a shared library, you may replace the bundled GMP shared library file in the release directory with a modified, ABI-compatible build of GMP in accordance with Section 4(d)(1) of the GNU LGPLv3.

### License Text & Official Source Code

- **GNU LGPL v3.0 Full Text**: https://www.gnu.org/licenses/lgpl-3.0.html (plain text: https://www.gnu.org/licenses/lgpl-3.0.txt) — bundled in the repository and release archives at [`licenses/COPYING.LESSER`](licenses/COPYING.LESSER)
- **GNU GPL v3.0 Full Text** (incorporated by reference in LGPL v3.0): https://www.gnu.org/licenses/gpl-3.0.html (plain text: https://www.gnu.org/licenses/gpl-3.0.txt) — bundled in the repository and release archives at [`licenses/COPYING`](licenses/COPYING)
- **GNU GPL v2.0 Full Text**: https://www.gnu.org/licenses/old-licenses/gpl-2.0.html
- **Official GMP Source Tarballs**:
  - https://gmplib.org/download/gmp/
  - https://ftp.gnu.org/gnu/gmp/

---

## 2. `mpz_aprcl` — APR-CL Primality Proving Routine (v1.2)

- **Upstream Project**: https://sourceforge.net/projects/mpzaprcl/ (mirrored in [`bbuhrow/yafu/top/aprcl`](https://github.com/bbuhrow/yafu/tree/master/top/aprcl))
- **Bundled Source Path**: [`third_party/mpz_aprcl/`](third_party/mpz_aprcl/) (`mpz_aprcl.h`, `mpz_aprcl.c`, `jacobi_sum.h`, unmodified)
- **Copyright**: Copyright 2011-2015 David Cleaver (C/GMP conversion approved under LGPL by Dario Alejandro Alpern on 2012-11-12 and by Toby Moxham on behalf of Jason Moxham on 2013-04-14).
- **License**: **GNU Lesser General Public License v3.0 or later (LGPL-3.0-or-later)**.
- **Linking Method**: **Dynamic linking (shared library)** under the terms of **LGPLv3**.
  - Windows (`x86_64`): `libmpz_aprcl.dll` resolved from the executable directory.
  - Linux (`x86_64`): `libmpz_aprcl.so` resolved via `$ORIGIN` RPATH/RUNPATH.
  - macOS (`arm64`): `libmpz_aprcl.dylib` resolved via `@executable_path`.

Because `mpz_aprcl` is dynamically linked as a shared library and its complete unmodified source code is included under `third_party/mpz_aprcl/`, you may modify `third_party/mpz_aprcl/` and replace the shared library with an ABI-compatible build in accordance with Section 4(d)(1) of the GNU LGPLv3.
