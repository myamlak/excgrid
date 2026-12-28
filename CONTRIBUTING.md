# Contributing

Bug reports, questions and pull requests are welcome. For a new feature, open an
[issue](https://github.com/myamlak/excgrid/issues) first, so that we can agree on the interface.

## Build and test

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure --parallel 4
```

CMake 3.25 and a C++23 compiler are needed. The tests download GoogleTest. The comparisons with Libxc need Python 3.12 on
Linux: `pip install -r requirements-verif.txt`, then `python3 tools/verify_pyscf.py`.

## A pull request

- contains one change and a test that fails without it,
- raises the version in `CMakeLists.txt`, `Doxyfile` and `CITATION.cff`,
- says where a formula comes from and what confirms it,
- passes CI. If a check fails, repair the code and not the check.

The [maintainer guide](docs/maintainer-guide.md) shows how to
[add a functional](docs/maintainer-guide.md#add-a-functional). It takes one short struct and one line in a list.

## Style

- `clang-format` 22 with the [settings](.clang-format) of the repository.
- `PascalCase` for types and functions, `camelCase` for variables, `_camelCase` for private members, `kPascalCase` for constants
  and enumerators.
- Doxygen comments with `\param`, `\returns` and `\ingroup` for everything public;
  `cmake --build build --target excgrid-docs` must give no warning.
- No exceptions. A function that can fail returns `excgrid::Result<T>` or a status.
- Comments say why, in one or two sentences.
- The headers in `include/excgrid/vector` compile as C++20 and with NVCC.
- The files in `generated` are written by `tools/regenerate.py` and not by hand.

## Versions

excgrid follows [semantic versioning](https://semver.org). A change of a formula, of a default or of the public interface that can
break a program raises the first number, a new feature the second, a repair the third. Results may change in the last digits
in every version. `include/excgrid/internal` is not public.

## License

Contributions are under the [BSD-3-Clause license](LICENSE) of the project. Code or data from others needs an entry in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
