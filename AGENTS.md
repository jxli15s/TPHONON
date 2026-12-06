# TPHONON agent instructions

Layout: library

- Build and test with `make && make test`; run the full suite after any change to `src/`.
- Every development change gets `changes/<YYYY-MM-DD>_<slug>.md`, committed before the code change,
  with its acceptance declared up front. A structural change and a numerical change never share a
  commit.
- `tests/fixtures/expected/` holds frozen outputs of the version named in its `PROVENANCE.md`.
  Regenerate them only in a commit of their own, with old and new values recorded in the change
  file.
- Bit-identical output is required only when compiler, flags, LAPACK and machine are all the same;
  otherwise compare under the tolerances the tests declare.
- The legacy example directories under `/Volumes/T9/work/dft/` belong to their projects: read them,
  never edit them.
- Repository docs are in English.
