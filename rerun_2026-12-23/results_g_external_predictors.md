# Results — plan v5 item G, GerNA-Bind and SMRTnet

**Run 2026-12-23, last and strictly non-blocking, time-boxed as the brief specified.** Neither model
was run. Three findings came out of the attempt anyway, and the first of them is worth more than a
score would have been.

## 1. GerNA-Bind's released checkpoints are trained on ROBIN, so it cannot check this project

`GENTEL-lab/GerNA-Bind` (MIT, last pushed 2025-12-15) ships no weights; `Model/get_weights.sh`
fetches eight checkpoints from Zenodo record 17770641, four of them named `Robin_random.pth`,
`Robin_RNA.pth`, `Robin_mol.pth` and `Robin_both.pth`. The repository's own training command
confirms what the names imply:

```
python train_model.py --dataset Robin --split_method random --model_output_path Model/
```

**The four ROBIN checkpoints are four split regimes of a model fitted to the ROBIN screen** — random,
unseen-RNA, unseen-molecule, and both-unseen. So GerNA-Bind cannot give this project an independent
read on its own labels: the labels are its training data.

This matters beyond tonight. **A published GerNA-Bind figure on ROBIN is not commensurable with a
held-out AUROC from this project**, and any later comparison must say which split the quoted number
came from. Only `Robin_both` approaches a fair comparison, and even that model saw ROBIN compounds
and ROBIN targets in its other folds.

What GerNA-Bind *could* still provide, and this is the honest framing for a later session, is an
**upper bound**: how much a purpose-built geometric RNA–ligand model extracts from these same labels
when it is allowed to train on them. That is a useful ceiling to compare 0.69–0.71 against. It is not
a validation.

## 2. The inference path requires unpickling a third-party archive, so it was not run

`inference_affinity.py` opens its input with `pickle.load`, and the input is the pre-processed dataset
from the same Zenodo record. **Unpickling a downloaded archive executes arbitrary code**, so it was
not done on this machine. Running GerNA-Bind properly would mean rebuilding its preprocessing from
the RNA and ligand inputs rather than loading its shipped pickle, which is a real piece of work and
not a time-boxed one.

## 3. Both environments predate this machine's GPU; SMRTnet is also too large for the time box

| | GerNA-Bind | SMRTnet |
|---|---|---|
| repository | `GENTEL-lab/GerNA-Bind`, MIT | `Yuhan-Fei/SMRTnet`, MIT, pushed 2026-01-05 |
| weights shipped | no — Zenodo 17770641 | no — Zenodo 14715564 |
| weight size | 143 MB per checkpoint | **3.66 GB** model zip, **plus** two language models (MoLFormer, RNASwan-seq) |
| pinned stack | `cudatoolkit=10.2`, Python 3.8 | `torch==2.4.1+cu118` |

The local GPU is Blackwell `sm_120` and needs CUDA 12.8 builds. **Neither pinned environment can use
it**, which is the same wall item F hit with the co-folding predictors. CPU inference would be
possible for GerNA-Bind at 143 MB; it was not attempted because of finding 2. SMRTnet's download
alone — 3.66 GB plus the two language models — is beyond a strictly non-blocking item on a night with
the decoy benchmark still finishing, and it is the right thing to cut.

## 4. What a later session should do, in order

1. **Do not** quote a GerNA-Bind ROBIN number beside this project's held-out numbers without naming
   its split. That is the finding, and it costs nothing to apply.
2. If an upper bound is wanted, run `Robin_both` only, rebuild the preprocessing rather than loading
   the shipped pickle, and report it explicitly as a train-on-ROBIN ceiling.
3. SMRTnet is a separate half-day: 3.7 GB of weights, two language models, and a CPU-only run on a
   stack pinned to CUDA 11.8. It is not a quick check and should not be scheduled as one.

## Provenance

- `[VERIFIED]` repository identities, licences, push dates, release counts, the absence of shipped
  weights, the Zenodo URLs, the `pickle.load` call site, and both weight sizes — read from the GitHub
  API, the cloned trees, and HTTP `content-length` on the Zenodo files, tonight.
- `[VERIFIED]` the training command, quoted above from `GerNA-Bind/README.md`.
- `[INFERRED]` that `Robin_both` is the both-unseen split. The naming matches the four
  `--split_method` values the README shows, but the split's construction was not read.
- **Not claimed:** any statement about either model's accuracy. Neither was run.
