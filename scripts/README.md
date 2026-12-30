# Scripts

Helpers for setting up inputs. Nothing here is imported by the package.

- `fetch_1kgp_panel.sh` downloads the 1000 Genomes sample panel and
  writes a `.provenance` file beside it recording the URL, the retrieval
  time and the checksum.

Truth sets are not scripted. The GeT-RM consensus tables are published
as spreadsheets whose layout changes between releases, and a transcription
that silently half-succeeds is worse than one done by hand and checked
with `diplobench validate-truth`.
