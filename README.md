# OpenVAXX

An open pipeline for designing personalized neoantigen vaccine candidates for rare, low-mutation-burden cancers, starting with osteosarcoma.

**Status: early research prototype. Not validated. Not for clinical use.** Nothing here is medical advice or a treatment recommendation.

## Why this exists

Osteosarcoma is a rare bone cancer, mostly in children and young adults, with about 1,000 new US cases a year. Checkpoint inhibitors have shown very little benefit in it: across three pediatric trials, none of 31 evaluable patients had a radiological response (Palmerini et al., 2021). One likely reason is that the tumor carries few mutations for the immune system to notice. A personalized vaccine tries to supply a target instead of waiting for one. There is very little open, reproducible tooling built around this kind of cancer, and OpenVAXX is an attempt to build some, in public.

## What is in this repo

| Path | What it is |
| --- | --- |
| `vaccine_builder.py`, `api.py` | Small Python module and FastAPI service that rank candidate peptides from a pVACtools-style table and assemble a polyepitope mRNA construct (FASTA). |
| `pipeline/OPENVAXX_Pipeline.ipynb` | The analysis notebook built on public data from one osteosarcoma patient. Runs in Colab or locally via `pipeline/colab_compat.py`. |
| `pipeline/quarantined/` | Notebook cells removed from the main notebook because they invented numbers or depended on cells that did. Kept for reference only. |
| `docs/` | Limitations, data sources, known issues, roadmap. |
| `tests/` | Tests for the builder and integrity checks for the notebook. |

## What it does and does not show

It ranks candidate peptides and assembles a construct from a patient's variant and HLA data. A high rank means a peptide is predicted to bind that patient's HLA. It does not show that the peptide is naturally processed, presented, or recognized by a T cell, and it has not been tested in any lab. See `docs/LIMITATIONS.md`.

## Quick start

```bash
git clone https://github.com/sepehrsabet/openvax.git
cd openvax
pip install -r requirements-dev.txt
pytest
```

To run the API locally:

```bash
pip install -r requirements.txt
uvicorn api:app --reload --port 8080
```

To work in the notebook, open it in Colab, or:

```bash
pip install -r requirements-pipeline.txt
jupyter notebook pipeline/OPENVAXX_Pipeline.ipynb
```

Outside Colab, set `CANDIDATE_TSV_PATH` and `TIMEPOINT_TSV_DIR` (a folder of `T0.tsv`, `T1.tsv`, and so on) instead of using the upload widget. `Dockerfile.pipeline` and `.devcontainer/` are written but have not been built or tested yet.

## Data

The patient data comes from the public osteosarcoma dataset at osteosarc.com. See `docs/DATA_SOURCES.md` for sources and the validation data planned next.

## Known problems

Read `docs/KNOWN_ISSUES.md` before relying on any output. It lists defects found in code review, notebook cells that have not been reviewed, and the silent-fallback problem that still affects the notebook.

## Roadmap

Run the notebook end to end, remove the remaining silent fallbacks, add RNA expression filtering and clonal tagging, validate on a second dataset (TARGET-OS), and containerize. Details in `docs/ROADMAP.md`.

## Contributing

Issues and pull requests are welcome, especially corrections. See `CONTRIBUTING.md`.

## License

MIT (see `LICENSE`). Some third-party tools this work depends on may have their own license terms, including restrictions on commercial use. Check each tool before reusing it commercially.
