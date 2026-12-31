# Third-Party Licenses

The source code of this project is licensed under the MIT License (see [`LICENSE`](LICENSE)).

Prebuilt release distributions bundle the shared library listed below.

---

## GNU Multiple Precision Arithmetic Library (GMP)

- **Upstream Project**: https://gmplib.org/
- **Copyright**: Copyright 1991-2026 Free Software Foundation, Inc.
- **License**: Dual-licensed under the **GNU Lesser General Public License v3 (LGPL-3.0-or-later)** and the **GNU General Public License v2 (GPL-2.0-or-later)**.
- **Linking Method**: **Dynamic linking (shared library)** under the terms of **LGPLv3**.
  - Windows (`x86_64`): `libgmp-10.dll` (and `libgmpxx-4.dll` if required at runtime) resolved from the executable directory.
  - Linux (`x86_64`): `libgmp.so.10` (and `libgmpxx.so.4` if required at runtime) resolved via `$ORIGIN` RPATH/RUNPATH.
  - macOS (`arm64`): `libgmp.10.dylib` (and `libgmpxx.4.dylib` if required at runtime) resolved via `@executable_path`.

Because GMP is dynamically linked as a shared library, you may replace the bundled GMP shared library file in the release directory with a modified, ABI-compatible build of GMP in accordance with Section 4(d)(1) of the GNU LGPLv3.

### License Text & Official Source Code

- **GNU LGPL v3.0 Full Text**: https://www.gnu.org/licenses/lgpl-3.0.html (plain text: https://www.gnu.org/licenses/lgpl-3.0.txt)
- **GNU GPL v2.0 Full Text**: https://www.gnu.org/licenses/old-licenses/gpl-2.0.html
- **Official GMP Source Tarballs**:
  - https://gmplib.org/download/gmp/
  - https://ftp.gnu.org/gnu/gmp/
