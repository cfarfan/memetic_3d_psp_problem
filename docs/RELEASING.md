# Cutting a release

The sequence, and the things that are easy to get wrong.

## Before tagging

1. **The run machine is on the tag's commit.** This has already gone wrong once: a comparison ran
   on a checkout three commits behind, with two search parameters transposed, and the write-up had
   to be corrected rather than published. Check it, do not assume it:
   ```sh
   ssh <host> 'cd <repo> && git log --oneline -1'
   ```
2. `make check` — Python tests, Rust tests, ruff, clippy.
3. Every number quoted in `README.md`, `CHANGELOG.md` and `paper/` traces to a file in `results/`.
4. `CHANGELOG.md` has a dated heading instead of `unreleased`.
5. `CITATION.cff` has `version:` and `date-released:` set.
6. `pyproject.toml` `version` matches the tag without its `v`.

## Tag and assets

```sh
git tag -a v0.1.0 -m "..." && git push origin v0.1.0
make release-assets VERSION=v0.1.0
gh release create v0.1.0 --title "..." --notes-file docs/release-notes-v0.1.0.md \
  dist/release/v0.1.0/*.tar.gz dist/release/v0.1.0/SHA256SUMS
```

The assets are derived data the repository deliberately does not track: the APL tables (~12 MB
compressed), the benchmark targets and decoy sets, and the measurements with their run logs. Each
archive carries a `MANIFEST.txt` naming the commit and the command that produced it.

## What NOT to put in a release

- **Third-party figures and papers.** Already excluded from the repository and its history. They
  are cited, not redistributed.
- **The thesis document itself** — all rights reserved, not under the MIT licence.
- **Raw PDB downloads** (`data/raw/`, ~1.2 GB). Regenerable, and RCSB is the better source.
- **Anything naming other people as authors of this software.** The four co-authors of the paper
  are credited where credit is due: `CITATION.cff` makes that paper the *preferred* citation, so
  citing this repository cites all five of them. What must not happen is listing them as authors
  of this reimplementation, which they did not write - crediting the research and claiming the
  code are different things, and the file keeps them apart.

## Zenodo

Deferred deliberately. A Zenodo deposit mints a permanent public record, and the planned metadata
names all five authors of the TCBB paper. **Four of them have not been asked.** Their agreement
comes before the deposit, not after. The decided metadata — authors, CC-BY-4.0, draft on the real
zenodo.org — is recorded and unchanged; only the asking is outstanding.

Rights over `legacy/` are likewise unsettled: the thesis was produced at Universidad de Santiago
de Chile under FONDECYT Iniciación 11121288, and the project's principal investigator should
confirm before that directory stays published under the MIT licence. The rewrite in `src/` is not
affected.
