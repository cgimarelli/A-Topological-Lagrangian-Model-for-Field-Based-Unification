# Mathematical Python Audits — A Topological Lagrangian Model for Field-Based Unification v2

This directory contains the deterministic Python verification and figure-generation suites accompanying Papers 1–9 of **A Topological Lagrangian Model for Field-Based Unification v2**.

## Verification Suites

* `tlm_main_paper_audit_and_figures.py` — Paper 1 verification suite and figure generators
* `tlm_essay_2_audit_and_figures.py` — Paper 2 unified action, kinematics, and Helmholtz–Hodge suite
* `tlm_essay_3_audit_and_figures.py` — Paper 3 non-orientable spacetime, symmetries, and quantum mechanics suite
* `tlm_essay_4_audits_and_figures.py` — Paper 4 electromagnetism and fundamental constants suite
* `tlm_essay_5_audits_and_figures.py` — Paper 5 particle masses, Higgs sector, and hadronic physics suite
* `tlm_essay_6_audits_and_figures.py` — Paper 6 atomic and spectroscopic sector suite
* `tlm_essay_7_audit_and_figures.py` — Paper 7 cosmology, dark sector, and universal N = 25 stack suite
* `tlm_suite_essay_8_audit_and_figures.py` — Paper 8 synthesis benchmarks and atlas figure generators
* `tlm_suite_audit_sa_1_8.py` — Cross-paper analytical and numerical verification suite (SA 1–8)
* `tlm_derivation_audits.py` — Paper 9 first-principles symbolic and numerical derivation audits

## Running Locally

```bash
pip install numpy scipy sympy matplotlib
python tlm_main_paper_audit_and_figures.py
