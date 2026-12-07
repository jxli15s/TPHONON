# TPHONON

Topological analysis of phonons from first-principles (phonopy) force constants: bulk bands and
DOS, band-crossing search, local bands, Berry curvature and Wilson-loop chirality of Weyl and nodal
points, surface DOS from the surface Green's function, and slab bands. Fortran 90 with LAPACK.
Formerly Xphonon 3.2 (Jiangxu Li & Qing Xie, 2017–2019).

## Build, install, test

```bash
make              # builds build/TPHONON (on macOS, SDKROOT is set automatically)
make install      # copies it to ~/bin/TPHONON (PREFIX=... to change)
make test         # full test suite (needs python3 with numpy)
```

## Run

Run `TPHONON` in a directory holding the input files and choose a mode from the menu. Every
prompt reads standard input, so runs can be scripted:

```bash
printf '1\n' | TPHONON            # mode 1: bulk bands along KPATH3D
```

A worked example on monolayer graphene: [`examples/graphene/`](examples/graphene/).

## Documentation

Website: https://jxli15s.github.io/TPHONON/ (introduction, usage, the graphene example, papers).

- [`docs/implementation/usage.md`](docs/implementation/usage.md): input files, the 19 modes and
  their outputs, conventions, known limitations.
- [`docs/implementation/architecture.md`](docs/implementation/architecture.md): source map and
  build notes.
- [`docs/refs/references.md`](docs/refs/references.md): method references and the group's
  topological-phonon papers.
- [`CHANGELOG.md`](CHANGELOG.md): versions; [`changes/`](changes/): one record per change.

## License

MIT, see [`LICENSE`](LICENSE). © 2017–2026 Jiangxu Li and Qing Xie.
