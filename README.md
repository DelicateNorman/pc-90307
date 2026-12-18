# PC-90307 | Exact exponents for quantum state exclusion

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2943) · [Paper](proof.pdf) · [Proof and sources](submission/proof.md) · [Log](log.md) · [Diagnostics](check_output.txt) · [SDP comparison](compare_output.txt)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each) for supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, checks and writing.

**Partial result.** For distinct full-rank states in dimension $d$, put $g=\min_i(\det\rho_i)^{1/d}$. Under the flag coverage condition (5) the optimal exclusion exponent is $-\ln(dg)$, as a limit. Strict coverage gives a polynomial factor $n^{-(d^2-1)/2}$ and leading constants by residue class. The method uses Keyl's covariant estimator with a minimum likelihood decision and separate optimization of the representation blocks for the prefactor.

For tetrahedral qubit states of Bloch radius $0<r\le 3/5$ we get exactly $-\ln(1-r^2)/2$. At the proposal's $r=9/10$ we get the lower bound $\ln(35/17)$ only. Section 6 gives irreducible examples in every dimension. For these exact families the regularized measured lower bound is strictly suboptimal. Even adaptive disjoint block protocols with only classical memory and a sufficiently small linear block cap lose exponent. The general problem remains open here.

## Reproduction

The paper is for expert review. There is no official checker. Run the [independent tests](submission/check.py) with assertions enabled. The [optional comparison](submission/compare.py) uses the SDP solver in Qian's [pinned proposal file](https://github.com/QingyunQian/OpenProblemHunter/blob/50ffd7acec190a02f4d8d46ae61e3d440b2b9e3d/proposals/quantum-state-exclusion-error-exponent/verify.py). Download that file as verify.py outside this repository and pass its location to the comparison. The script executes the supplied Python file. Tested with Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -IB submission/check.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -IB submission/compare.py /path/to/verify.py
~~~

The comparison reports floating-point midpoints, not certified enclosure endpoints. The independent branching checks use integers; all matrix tests allow numerical error. No extrapolation from small blocks is used in the proof. For the proposal's own five calibration suites run verify.py separately without arguments.

To build the paper with Pandoc and TeX Live (newtx and sourcesanspro):

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

[Selected technical events](trace/actions.jsonl) include UTC timestamps, exploratory steps, literature checks, drafts and test code. Descriptions are edited and outputs excerpted; private information and unrelated work are omitted. Empty output indicates no retained text. The paper supersedes all drafts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
