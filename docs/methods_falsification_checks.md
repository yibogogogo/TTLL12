# Falsification checks — PC spline, shared-gene removal, module score, CD8 interaction, granulocyte survival

Following the Astra-plan analysis, five sensitivity/falsification tests were run on the same curated data (baseline paired n=326 unless stated). This note records what survived and what did not.

## 1. Nonlinear plasma-cell adjustment and PC tertiles

For the 124 cross-compartment pairs that passed raw, linear-partial and permutation FDR thresholds, we replaced linear `pcscorebiopsy` adjustment with a restricted cubic spline (`ns(pcscorebiopsy, df=3)`) plus ISS, age, sex and site; residuals of rank-transformed scores were correlated. We also stratified by PC-score tertiles.

- All **124/124** pairs retained BH-FDR<0.05 after PC spline adjustment; raw vs spline-partial rho sign identical for all 124.
- Median |rho|: raw **0.260** → linear partial **0.193** → spline partial **0.190** (some attenuation, but not disappearance).
- PC-tertile sign consistency across all three tertiles: **121/124** pairs; **84/124** pairs significant (p<0.05) in at least two tertiles.
- Examples:
  - CD138⁺ amino-acid metabolism ↔ WBM amino-acid metabolism: raw 0.569 → spline partial 0.560 (p=4.2e-28, FDR=5.1e-26).
  - CD138⁺ DNA replication ↔ WBM granulopoiesis: -0.323 → -0.235 (FDR 1.7e-4).
  - CD138⁺ RNP complex biogenesis ↔ WBM granulocyte differentiation: -0.362 → -0.212 (FDR 4.4e-4).
  - CD138⁺ RNA processing ↔ WBM hematopoietic cell lineage: -0.361 → -0.202 (FDR 6.6e-4).
- Table: `results/tables/deep_falsify_pc_spline.tsv`, `deep_falsify_pc_tertile.tsv`.

**判断**：PC-score 非线性混杂没有推翻主要耦联，但效应量普遍从 ~0.3–0.6 降到 ~0.2；仍属观察性关联，不能排除未测的肿瘤负荷/细胞组成混杂。

## 2. Remove genes shared by CD138⁺ and WBM gene sets

For each of the 124 robust pairs, genes present in both gene sets were removed from both sets; pair-specific ssGSEA scores were recomputed on the 326 paired expression matrices (ranks cached).

- 45/124 pairs had ≥1 shared gene (maximum 216 shared genes; 9 pairs shared >10 genes).
- After removing shared genes, raw-correlation sign was unchanged in **121/124**; BH-FDR<0.05 remained in **111/124** (34/45 among pairs with any shared genes; 77/79 among pairs with no shared genes).
- Three sign flips after shared-gene removal:
  - CD138⁺ amino-acid metabolism ↔ WBM glutamine metabolism (15 shared genes; raw 0.222 → -0.056, p=0.31).
  - CD138⁺ glutamine metabolism ↔ WBM glutamine metabolism (15 shared genes; 0.187 → -0.053, p=0.34).
  - CD138⁺ ER-stress response ↔ WBM type I IFN response (2 shared genes; -0.160 → 0.034, p=0.54).
- The main RNA/ribosome/RNP ↔ granulopoiesis/hematopoiesis pairs have few shared genes (0–3) and remain essentially unchanged (e.g., RNA processing ↔ granulocyte migration -0.376 → -0.377).
- Table: `results/tables/deep_falsify_shared_genes.tsv`.

**判断**：共享基因不能解释绝大多数 RNA/核糖体/RNP ↔ 造血耦联；但同一代谢通路的交叉相关（氨基酸/谷氨酰胺）会因共享基因而虚高，需要在写作中剔除或特别限定。

## 3. TTLL12 WGCNA blue-module score instead of single gene

Using the MMRF WGCNA blue module (725 genes; 586 present in GSE136337 > baseline paired 326), a mean gene-wise z-score was computed and correlated with the 45 WBM programs, alongside PC-spline partial correlations and TTLL12 single-gene comparison.

- Strongest module correlations:
  - granulocyte differentiation rho = -0.228 (p=3.5e-5); spline partial -0.136 (p=0.015)
  - amino-acid metabolism rho = 0.224 (p=4.8e-5); spline partial 0.189 (p=6.3e-4)
  - granulopoiesis rho = -0.223 (p=5.1e-5); spline partial -0.094 (p=0.093)
  - myeloid leukocyte mediated immunity rho = -0.218 (p=7.7e-5); spline partial -0.116 (p=0.038)
  - inflammatory response rho = -0.209; iron/heme -0.190; hematopoietic lineage -0.190
- TTLL12 single-gene correlations for the same WBM programs are near zero (e.g., granulopoiesis -0.013, p=0.816; granulocyte differentiation -0.0065, p=0.907).
- Table: `results/tables/deep_falsify_ttll12_module.tsv`.

**判断**：模块水平能复现“肿瘤生物合成程序 ↔ 造血程序”的方向（部分被 PC spline 衰减），而 TTLL12 单基因不行。这支持把叙事放在 **TTLL12 所属模块/程序**，但 blue module 含 725 个基因，不能把模块效应归因于 TTLL12 本身；需要独立验证和功能实验。

## 4. CD8 T-cell × TTLL12 interaction robustness

- Continuous PFS interaction (MCP-counter CD8 T cells × TTLL12_z, adjusted PC/ISS/age/sex/site, n=324): interaction HR **1.236** (1.073–1.424), p=0.00326; bootstrap (1000 resamples) HR median **1.234** (95% CI 1.079–1.428); however **PH assumption p=0.0336** for the interaction term (violated) and Schoenfeld residual test indicates the interaction effect is likely time-dependent.
- Categorical TTLL12 High/Low × continuous CD8 PFS: interaction HR 1.224 (0.903–1.660), **p=0.193** (not significant).
- CD8 low vs high tertile × TTLL12 continuous PFS: HR 1.670 (1.134–2.460), p=0.0094, n=216 (small subgroup; PH not estimable robustly).
- OS continuous interaction: HR 1.173 (1.008–1.366), p=0.0397; PH p=0.108.
- Table: `results/tables/deep_falsify_cd8_interaction.tsv`.

**判断**：连续模型的效应量在 bootstrap 中稳定，但 PH 假设显著违背且分类 TTLL12 分组不显著；因此该交互不足以作为可靠结论，建议降级为假设，若继续应有预先规定的 time-dependent model 和外部队列。

## 5. Granulopoiesis/eosinophil/neutrophil survival with PC spline + b2m

Baseline 354, complete b2m subset n=346 (185 PFS events, 148 OS events); base model: `ns(pcscore, 3) + b2m + ISS + age + sex + site`; compare C-index and LRT.

| score | endpoint | HR (95% CI) | p | base→score C-index | ΔC-index | LRT p |
|---|---|---|---:|---:|---:|---:|
| WBM granulopoiesis | PFS | 0.807 (0.693–0.940) | 0.0058 | 0.6562→0.6588 | 0.0026 | 0.0114 |
| WBM granulopoiesis | OS | 0.784 (0.662–0.927) | 0.0045 | 0.6843→0.6876 | 0.0033 | 0.0091 |
| xCell Eosinophils | PFS | 0.725 (0.603–0.872) | 0.00064 | 0.6562→0.6680 | 0.0118 | 0.00089 |
| xCell Eosinophils | OS | 0.709 (0.577–0.871) | 0.0010 | 0.6843→0.6965 | 0.0122 | 0.0014 |
| xCell Neutrophils | PFS | 0.812 (0.658–1.002) | 0.052 | 0.6562→0.6585 | 0.0023 | 0.057 |
| xCell Neutrophils | OS | 0.777 (0.616–0.982) | 0.034 | 0.6843→0.6842 | -0.0001 | 0.039 |
| xCell GMP | PFS | 0.772 (0.651–0.916) | 0.0029 | 0.6562→0.6614 | 0.0051 | 0.0050 |
| xCell GMP | OS | 0.757 (0.629–0.911) | 0.0032 | 0.6843→0.6907 | 0.0065 | 0.0055 |

- Table: `results/tables/deep_falsify_granulocyte.tsv`.

**判断**：在 PC 样条 + b2m 校正后，WBM granulopoiesis 和 xCell Eosinophils 仍与较好 PFS/OS 相关；但增量 C-index 很小（0.003–0.012），临床增量价值有限；xCell Neutrophils 的 PFS 已到临界。需要外部验证与流式/血常规数据。

## Overall verdict after falsification

- **保留（中至高，仍为观察性）**：CD138⁺ RNA/核糖体/RNP 生物合成程序 ↔ WBM 粒系/红系/造血程序的负耦联；PC 样条和共享基因去除后大多数仍成立。可写为“程序水平的跨区室关联”，不能写成 TTLL12 单基因因果作用。
- **保留但降级/限定**：Type17 的旧解释、blue module 关联（模块水平可以，TTLL12 单基因不行）、WBM 粒系/嗜酸粒细胞的保护性关联（校正后仍显著但 C-index 增量小）。
- **不保留为可靠结论**：TTLL12 × CD8 T 细胞 PFS 交互（PH 假设违背、TTLL12 分类交互不显著）；仅作为探索性假设。
- 仍需：外部队列、单细胞/流式、官方去卷积实现、功能实验（TTLL12 与核糖体生物合成/应激抵抗，而非微环境直接调控）。

## Files and scripts

- Script: `scripts/33_falsification_checks.R`
- Result tables: `results/tables/deep_falsify_pc_spline.tsv`, `deep_falsify_pc_tertile.tsv`, `deep_falsify_shared_genes.tsv`, `deep_falsify_ttll12_module.tsv`, `deep_falsify_cd8_interaction.tsv`, `deep_falsify_granulocyte.tsv`.
