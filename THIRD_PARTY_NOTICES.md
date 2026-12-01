# Third-party software and data

The root MIT license covers Batch Gene Conservation Visualizer's own code. It does not replace
licenses on third-party components, downloaded executables, models or data.
The distribution metadata uses `MIT AND BSD-3-Clause` to include its vendored
3Dmol assets and Go notice; project-owned code itself remains MIT.

## Included in the Python distribution

- **3Dmol.js 2.5.5**: BSD-3-Clause, including upstream GLmol, Three.js and jQuery
  notices. Full text: `genecontext/vendor/3Dmol-LICENSE.txt`; the distribution's
  extracted JS notice is `genecontext/vendor/3Dmol-min.js.LICENSE.txt`.
  Source: <https://github.com/3dmol/3Dmol.js/tree/2.5.5>.
- **Go runtime** in optional compiled launchers: BSD-3-Clause-style Go license,
  retained at `genecontext/vendor/review/LICENSE-Go.txt`. Launcher source is
  project code. The ordinary wheel does not bundle scientific executables.

## Installed or obtained separately

These projects retain their own licenses and attribution. Consult the exact
installed version; their source is not relicensed by the root MIT license.

| Component | Role | Upstream license/source |
| --- | --- | --- |
| SciPy (and its NumPy dependency) | Assignment optimization for synteny | BSD-3-Clause; <https://github.com/scipy/scipy/blob/main/LICENSE.txt>, <https://github.com/numpy/numpy/blob/main/LICENSE.txt> |
| Gemmi, optional | mmCIF structure parsing | MPL-2.0; <https://github.com/project-gemmi/gemmi> |
| Tiberius source, pinned `b3ea48f263a075260dbf1e91a412e82ccdc96d3c` | Independent CPU gene prediction | MIT at that revision; <https://github.com/Gaius-Augustus/Tiberius/blob/b3ea48f263a075260dbf1e91a412e82ccdc96d3c/LICENSE> |
| Tiberius weights | Prediction models | Fetched separately from URLs/checksums in `tiberius_backend.py`; source-code licensing does not establish separate weight/data terms. Model archives are not distributed in this source package. |
| BLAST+ | Sequence searches | NCBI terms/public-domain notice; <https://www.ncbi.nlm.nih.gov/BLAST/download.shtml> |
| samtools | FASTA indexing | MIT/Expat; <https://github.com/samtools/samtools/blob/develop/LICENSE> |
| miniprot | Protein-to-genome mapping | MIT; <https://github.com/lh3/miniprot/blob/master/LICENSE.txt> |
| MAFFT | Multiple alignment | Unix BSD; Windows all-in-one bundles have additional GPL/MSYS terms; <https://mafft.cbrc.jp/alignment/software/license.txt> |
| IQ-TREE | Gene tree inference | GPL-2.0; <https://github.com/iqtree/iqtree3> |
| trimAl, optional | Alignment trimming | GPL-3.0; <https://github.com/inab/trimal> |
| US-align, optional | Structural superposition | Upstream terms at <https://zhanggroup.org/US-align/>; installed separately, not included in source or wheel. |
| AUGUSTUS, optional alternative predictor | Gene prediction | Artistic-1.0; <https://github.com/Gaius-Augustus/Augustus> |

The isolated Tiberius runtime has its own pinned dependency file
`genecontext/tiberius_cpu_requirements.txt`. Preserve the license/metadata files
installed by its package manager; these packages are not embedded in the GCF
wheel. Dev-only JavaScript dependencies are pinned in `package-lock.json` with
license metadata, and installed into an ignored `node_modules/` directory.

## Data and external services

Swiss-Prot downloads retain UniProt Consortium CC BY 4.0 attribution, recorded
in the reference receipt: <https://www.uniprot.org/help/license>. Downloaded
assemblies, OpenTree responses, external structure predictions and user-supplied
inputs keep their source terms and provenance. They are not covered by GCF's
software license. No AlphaFold service submission is performed automatically.

Real sequence fixtures are attributed in `tests/fixtures/README.md` and
`examples/queries/README.md` where present; original accessions and source
records accompany the query bundles. The AUGUSTUS-derived `HS04636.fna` fixture
comes from the upstream example at the version stated in the fixture README;
it is third-party test data. Synthetic controls under `examples/minimal/` are
project material. Publishing research outputs requires their own data-availability
record, independently of releasing the tool.
