"""Build Supporting Information markdown (Tables S1-S10, Figures S1-S2) from revision/ results.
Usage: python3 -I make_supp.py <repo_root> <out.md>
"""
import sys, math
import numpy as np, pandas as pd
from scipy.stats import norm

R = sys.argv[1].rstrip('/')
OUT = sys.argv[2]
rv = R + '/revision'
TS = ' '

NAME = {'Hemoglobin': 'Haemoglobin', 'Hematocrit': 'Haematocrit',
        'Platelets fluorescent': 'Platelets (fluorescent)',
        'Reticulocyte hemoglobin': 'Reticulocyte haemoglobin'}
t2 = pd.read_csv(rv + '/ped_p2/results/table2_eqshift.csv')
ORDER = list(t2.analyte)
nm = lambda a: NAME.get(a, a)


def f(x, d=2):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return '–'
    s = f'{x:,.{d}f}'.replace(',', TS)
    return s.replace('-', '−') if s.startswith('-') else s


def table(cols, rows, widths=None):
    out = ['| ' + ' | '.join(cols) + ' |', '|' + '|'.join(['---'] * len(cols)) + '|']
    for r in rows:
        out.append('| ' + ' | '.join(str(c) for c in r) + ' |')
    return '\n'.join(out)


def ped_level(K, n, s):
    return 1 - (norm.cdf(K - s) - norm.cdf(-K - s)) ** n


def comb(ps):
    return 1 - np.prod([1 - p for p in ps])


split = lambda s, typ=float: [typ(x) for x in str(s).split('/')]
PB = '\n\n```{=openxml}\n<w:p><w:r><w:br w:type="page"/></w:r></w:p>\n```\n\n'
ABBR = ('abs., absolute count; CI, confidence interval; CV, coefficient of variation; '
        'K, control limit multiplier (target ± K SD); L1–L3, control levels 1–3; MCH, mean cell haemoglobin; '
        'MCHC, mean cell haemoglobin concentration; MCV, mean cell volume; MPV, mean platelet volume; '
        'Ped, probability of error detection; Pfr, probability of false rejection; RDW-CV, red cell distribution width; '
        'SD, standard deviation; TEa, allowable total error.')

md = []
md.append('---\ntitle: "Supporting Information"\n---\n')
md.append('**Internal quality control rules for a haematology panel based on reproducibility and biological '
          'variation: a single-laboratory study**\n')
md.append('Contents: File S1; Tables S1–S10; Figures S1–S2. Unless stated otherwise, rules are those of Table 1 '
          'of the article, control limits are the target ± K times the analyser-specific SD (highest analyser CV), '
          'n per control event is 2/3/2 for levels 1/2/3, and a systematic error is an equal proportional shift at '
          'all levels, set to the smallest level-specific critical systematic error. Data and code: reference 24 of '
          'the article (folder revision/).\n')

# ---------- File S1
md.append('# File S1. Rule-design tool\n')
md.append('File S1 is supplied as a separate file (File_S1_iqc-rule-designer.html). It is a single HTML page that '
          'runs in a current web browser without installation or network access. It reads an export of control '
          'results, computes the analyser-specific CVs, places the target at the pooled analyser mean and reports '
          'each analyser\'s offset, and for a chosen allowable total error shows sigma, the critical systematic '
          'error and the false-rejection and error-detection probabilities of single ±K SD rules (K from 1.5 to 6.0 '
          'in steps of 0.1, n results per level). It does not evaluate multirules. The panel preloaded in the tool '
          'reflects the initial derivation (version 1.2.0) and is shown for illustration; the rules of the article '
          'are those of Table 1. Source code and a spreadsheet template are in the deposited repository.\n')

# ---------- Table S1
vr = rv + '/validation/results'
g = pd.read_csv(vr + '/grid_compare.csv')
e = pd.read_csv(vr + '/excel_compare.csv'); ec = pd.read_csv(vr + '/excel_combined_compare.csv')
mc = pd.read_csv(vr + '/mc_compare.csv'); w = pd.read_csv(vr + '/westgard_anchors.csv')
pr = pd.read_csv(vr + '/panel_reproduction.csv')
# independent recomputation of Table 1 combined Pfr / Ped
dmax_pfr = dmax_ped = 0
vc = pd.read_csv(rv + '/variance_components/results/variance_components.csv')
for _, r in t2.iterrows():
    K = split(r.K); n = split(r.n, int)
    v = vc[vc.analyte == r.analyte].sort_values('level')
    cvA = list(v.cv_highest); cvR = list(v.cv_reproducibility)
    crit = [r.tea - 1.65 * c for c in cvR]; s = min(crit)
    pfr = 100 * comb([ped_level(k, m, 0) for k, m in zip(K, n)])
    ped = 100 * comb([ped_level(k, m, s / a) for k, m, a in zip(K, n, cvA)])
    dmax_pfr = max(dmax_pfr, abs(pfr - r.pfr)); dmax_ped = max(dmax_ped, abs(ped - r.ped_eq_comb))
wd = w.diff_pp.abs()
rows = [
    ['A', 'Distributed tool (HTML) and its source (JSX) vs analytic reference (SciPy)',
     f'{len(g):,} combinations'.replace(',', TS) + f': K 1.5–6.0, n 1–3, shift 0–6 SD', '< 1 pp',
     f'max abs. difference {g[["jsx_diff_pp","html_diff_pp"]].abs().max().max():.1e} pp', 'Pass'],
    ['B', 'Analysis script (hier2.py) vs analytic reference',
     f'{g.hier2.notna().sum():,}'.replace(',', TS) + f' combinations (K = shift excluded*)', '< 1 pp',
     f'max abs. difference {g.hier2_diff_pp.abs().max():.1e} pp', 'Pass'],
    ['C', 'Spreadsheet template vs analytic reference',
     f'{len(e)} single-level and {len(ec)} combined calculations', '< 1 pp',
     f'max abs. difference {max(e[["pfr_pp","ped_pp"]].abs().max().max(), ec[["pfr_comb_pp","ped_comb_pp"]].abs().max().max()):.1e} pp', 'Pass'],
    ['D', 'Analytic reference vs Monte Carlo simulation (10^6^ runs per condition)',
     f'{len(mc)} conditions, single rules and 1~3s~/2~2s~/R~4s~', '< 1 pp',
     f'max abs. difference {mc.diff_pp.abs().max():.3f} pp; max abs. z {mc.z.abs().max():.2f}', 'Pass'],
    ['E', 'Tool vs published power functions (Westgard et al., ref. 6)',
     f'{len(w)} values read from published tables and graphs', '< 1 pp',
     f'{(wd < 1).sum()} of {len(w)} within 1 pp; largest {wd.max():.2f} pp†', 'Pass†'],
    ['F', 'Tool vs rule table of the initial derivation (version 1.2.0)',
     f'{len(pr)} measurands: sigma, Pfr, Ped', '≤ 0.5 pp',
     f'sigma max abs. difference {(pr.sigma_pub - pr.sigma_tool).abs().max():.2f}; Pfr {(pr.pfr_pub - pr.pfr_tool).abs().max():.2f} pp; '
     f'Ped {(pr.ped_pub - pr.ped_tool).abs().max():.1f} pp‡', 'Pass'],
    ['G', 'Independent recomputation of Table 1 (combined Pfr and Ped) from the variance components',
     '18 measurands', '< 0.1 pp',
     f'max abs. difference Pfr {dmax_pfr:.1e} pp, Ped {dmax_ped:.1e} pp', 'Pass'],
]
md.append(PB + '# Table S1. Validation of the calculation engine\n')
md.append(table(['', 'Comparison', 'Scope', 'Criterion', 'Result', 'Verdict'], rows))
md.append('\n\nThe analytic reference computes the probability that at least one of n results falls outside ±K SD '
          'after a shift of s SD, 1 − [Φ(K − s) − Φ(−K − s)]^n^, and combines levels as 1 − Π(1 − P~level~). '
          'Monte Carlo seed 20261211. pp, percentage points. '
          '\\* In the analysis script a shift exactly equal to K caused a numerical error (log of zero) in the '
          'complementary error function; this case did not occur with the study data and has been corrected in '
          'version 2.0.0. † The two values outside 1 pp were read from published graphs (1~2s~ with N = 4, '
          'false rejection 18% vs exact 17.0%; 1~2s~ at 3 SD, 83% vs exact 84.1%); one tabulated value (1~3s~ at '
          '1 SD, 0.0280) is probably a typographical error for 0.0228. ‡ Differences reflect rounding of K and CV '
          'in the published table (largest for MCV).\n')
# S1b hand-worked
ex = [(3.0, 1, 0.0), (3.0, 2, 2.0), (2.5, 3, 1.0)]
rows = []
for K, n, s in ex:
    p = ped_level(K, n, s)
    tv = g[(g.k == K) & (g.n == n) & (abs(g['shift'] - s) < 1e-9)]
    tool = tv.html.iloc[0] if len(tv) else float('nan')
    rows.append([f'{K:.1f}', n, f'{s:.1f}',
                 f'1 − [Φ({K - s:.1f}) − Φ({-K - s:.1f})]^{n}^',
                 f'{100 * p:.3f}', f'{100 * tool:.3f}' if tool == tool else '–'])
md.append('\n**Table S1b. Hand-worked examples**\n')
md.append(table(['K', 'n', 'Shift (SD)', 'Expression', 'By hand (%)', 'Tool (%)'], rows))
md.append('\n\nΦ, standard normal cumulative distribution function.\n')

# ---------- Table S2 multirule
m = pd.read_csv(vr + '/multirule_final.csv')
m['o'] = m.measurand.map(ORDER.index); m = m.sort_values('o')
rows = [[nm(r.measurand), f'{r.sigma:.2f}', r.K, f'{r.Pfr_1ks:.2f}', f'{r.Pfr_multi:.2f}',
         f'{r.Ped_all_1ks:.1f}', f'{r.Ped_all_multi:.1f}', f'{r.Ped_all_1ks_matched:.1f}', r.K_matched,
         r.level_one, f'{r.Ped_one_1ks:.1f}', f'{r.Ped_one_multi:.1f}', f'{r.Ped_one_1ks_matched:.1f}'] for _, r in m.iterrows()]
md.append(PB + '# Table S2. Multirule (1~3s~/2~2s~/R~4s~) sensitivity analysis\n')
md.append(table(['Measurand', 'Sigma', 'K adopted', 'Pfr ±K (%)', 'Pfr multi (%)', 'Ped all, ±K (%)',
                 'Ped all, multi (%)', 'Ped all, ±K matched (%)', 'K matched', 'One level', 'Ped one, ±K (%)',
                 'Ped one, multi (%)', 'Ped one, ±K matched (%)'], rows))
md.append('\n\nMeasurands with sigma below 4 under the specification of Table 1. Probabilities by Monte Carlo '
          'simulation (10^6^ runs per condition) of the multirule applied within and across the levels of one '
          'control event (2~2s~ and R~4s~ across all results of the event). Ped all, equal proportional shift at '
          'all levels as in Table 1; Ped one, shift equal to the critical systematic error of the least sensitive '
          'level confined to that level. ±K matched, single ±K SD rule set with the highest all-level Ped whose '
          'combined Pfr does not exceed that of the multirule. multi, multirule.\n')

# ---------- Table S3 CVs and variance components
vc['o'] = vc.analyte.map(ORDER.index); v3 = vc.sort_values(['o', 'level'])
rows = []
for _, r in v3.iterrows():
    rows.append([nm(r.analyte) if r.level == 'L1' else '', r.level, f'{r.n:,}'.replace(',', TS),
                 f'{r.cv_highest:.2f} ({r.lo_highest:.2f}–{r.hi_highest:.2f}) {r.analyser_highest}',
                 f'{r.cv_pooled:.2f} ({r.lo_pooled:.2f}–{r.hi_pooled:.2f})',
                 f'{r.cv_reproducibility:.2f} ({r.lo_reproducibility:.2f}–{r.hi_reproducibility:.2f})',
                 f'{r.cv_reproducibility / r.cv_highest:.2f}',
                 f'{r.pct_analyser:.0f}', f'{r.pct_analyser_lot:.0f}', f'{r.pct_day:.0f}', f'{r.pct_within_day:.0f}'])
md.append(PB + '# Table S3. Imprecision estimates and variance components\n')
md.append(table(['Measurand', 'Level', 'n', 'Highest analyser CV (%) (95% CI), analyser', 'Pooled within-analyser CV (%) (95% CI)',
                 'CV~R~ (%) (95% CI)', 'CV~R~/highest', 'Analyser (%)', 'Analyser × lot (%)', 'Day (%)', 'Within day (%)'], rows))
md.append('\n\nResults expressed as percentage of the all-analyser mean of each control lot. Nested random-effects '
          'analysis of variance (analyser > analyser × lot > day > within day); negative variance estimates set to '
          'zero. CIs from the chi-square distribution, for CV~R~ with Satterthwaite degrees of freedom. Variance '
          'components are percentages of the total (reproducibility) variance. CV~R~, reproducibility CV.\n')

# ---------- Table S4 sigma and Ped by imprecision estimate
rows = []
for _, r in t2.iterrows():
    v = vc[vc.analyte == r.analyte].sort_values('level')
    K = split(r.K); n = split(r.n, int); cvA = list(v.cv_highest)
    cells = [nm(r.analyte), f'{r.tea:.2f}']
    for col in ['cv_highest', 'cv_pooled', 'cv_reproducibility']:
        cv = list(v[col]); sig = r.tea / max(cv)
        s = min(r.tea - 1.65 * c for c in cv)
        ped = 100 * comb([ped_level(k, mm, max(s, 0) / a) for k, mm, a in zip(K, n, cvA)])
        cells += [f'{sig:.2f}', f'{ped:.1f}']
    rows.append(cells)
md.append(PB + '# Table S4. Sigma and error detection by imprecision estimate\n')
md.append(table(['Measurand', 'TEa (%)', 'Sigma, highest analyser CV', 'Ped (%), highest analyser CV',
                 'Sigma, pooled CV', 'Ped (%), pooled CV', 'Sigma, CV~R~', 'Ped (%), CV~R~'], rows))
md.append('\n\nSigma = TEa / largest CV over the three levels. Ped is the combined error detection of the rules of '
          'Table 1 for an equal proportional shift set to the smallest level-specific critical systematic error, '
          'TEa − 1.65 × CV, computed with the CV named in the column; control limits remain in analyser-specific SD '
          'units, so Pfr is unchanged. The CV~R~ columns correspond to Table 1.\n')

# ---------- Table S5 allowable bias
rows = [[nm(r.analyte), r.ped_req and f'{r.ped_req:.0f}', f'{r.cv_allow:.2f}', f'{r.bias_allow:.2f}', r.K,
         r.ped_allow_levels, f'{r.ped_allow_comb:.1f}', 'Yes' if r.meets_allow else 'No',
         f'{r.max_ped_allow_budget:.1f}', r.K_max_ped_allow] for _, r in t2.iterrows()]
md.append(PB + '# Table S5. Error detection against the biological allowable bias\n')
md.append(table(['Measurand', 'Ped req. (%)', 'Allowable CV (%)', 'Allowable bias (%)', 'K (Table 1)',
                 'Ped per level (%)', 'Ped comb. (%)', 'Met', 'Best Ped within budget (%)', 'K for best Ped'], rows))
md.append('\n\nAllowable bias and CV from the biological variation tier used in Table 1 (for measurands designed on '
          'the Noklus limit, the minimum tier). Shift = allowable bias at all levels. Best Ped within budget, highest '
          'combined Ped among rule sets with combined Pfr ≤ 1.5%.\n')

# ---------- Table S6 shift definitions and one level
pl = pd.read_csv(rv + '/ped_p2/results/ped_sensitivity_perlevel_criterion.csv').set_index('analyte')
rows = []
for _, r in t2.iterrows():
    q = pl.loc[r.analyte]
    rows.append([nm(r.analyte), f'{r.ped_req:.0f}', r.crit_pct, q.K, f'{q.ped_crit_comb:.1f}', r.K,
                 f'{r.ped_eq_comb:.1f}', r.worst_level, f'{r.ped_single_worst:.1f}',
                 f'{r.max_minlevel_ped_budget:.1f}', r.K_max_minlevel])
md.append(PB + '# Table S6. Rule selection under the two shift definitions, and error detection with the shift confined to one level\n')
md.append(table(['Measurand', 'Ped req. (%)', 'Critical SE per level (%)', 'K, level-specific shift',
                 'Ped comb. (%)', 'K, equal shift (Table 1)', 'Ped comb. (%)', 'Least sensitive level',
                 'Ped one level (%)', 'Best one-level Ped within budget (%)', 'K for best one-level Ped'], rows))
md.append('\n\nLevel-specific shift: each level shifted by its own critical systematic error (definition used in the '
          'initial derivation). Equal shift: one proportional shift at all levels, equal to the smallest '
          'level-specific critical systematic error (definition used in the article). Ped one level: shift equal to '
          'the critical systematic error at the least sensitive level, other levels unshifted. Best one-level Ped, '
          'highest attainable value of the lowest single-level Ped with combined Pfr ≤ 1.5%. SE, systematic error.\n')

# ---------- Table S7 CV_R CI limits
rows = [[nm(r.analyte), f'{r.ped_req:.0f}', f'{r.sigma_lo:.2f}', f'{r.ped_eq_CVRhi:.1f}',
         'Yes' if r.ped_eq_CVRhi >= r.ped_req else 'No', f'{r.sigma_R:.2f}', f'{r.ped_eq_comb:.1f}',
         f'{r.sigma_hi:.2f}', f'{r.ped_eq_CVRlo:.1f}'] for _, r in t2.iterrows()]
md.append(PB + '# Table S7. Error detection with the reproducibility CV at the limits of its 95% CI\n')
md.append(table(['Measurand', 'Ped req. (%)', 'Sigma, CV~R~ upper limit', 'Ped (%), CV~R~ upper limit', 'Met',
                 'Sigma, CV~R~ estimate', 'Ped (%), estimate', 'Sigma, CV~R~ lower limit', 'Ped (%), CV~R~ lower limit'], rows))
md.append('\n\nRules of Table 1 with control limits unchanged; only the critical systematic error was recomputed '
          'with CV~R~ at the upper or lower 95% confidence limit at every level.\n')

# ---------- Table S8 TEa by source
ti = pd.read_csv(rv + '/tea_clinical/results/tiers.csv').set_index('analyte')
rows = []
for a in ORDER:
    r = ti.loc[a]
    c = lambda t, s: '–' if pd.isna(r[t]) else f'{r[t]:.2f} ({r[s]:.2f})'
    rows.append([nm(a), f'{r.CVI:.1f}', f'{r.CVG:.1f}', f'{r.cvR_max:.2f}', c('tea_optimal', 'sig_optimal'),
                 c('tea_desirable', 'sig_desirable'), c('tea_minimum', 'sig_minimum'), c('tea_noklus', 'sig_noklus'),
                 c('tea_clia', 'sig_clia'), c('tea_rili', 'sig_rili')])
md.append(PB + '# Table S8. Allowable total error and sigma by specification source\n')
md.append(table(['Measurand', 'CV~I~ (%)', 'CV~G~ (%)', 'Largest CV~R~ (%)', 'BV optimal', 'BV desirable',
                 'BV minimum', 'Noklus EQA', 'CLIA', 'Rili-BÄK'], rows))
md.append('\n\nValues are TEa (%) with sigma (TEa / largest CV~R~) in parentheses. BV, biological variation (EFLM '
          'database, ref. 15; CV~I~ and CV~G~ as in the article); TEa~BV~ = 1.65 × k × 0.5 × CV~I~ + k × 0.25 × '
          '(CV~I~² + CV~G~²)^0.5^ with k = 0.5, 1 and 1.5 for optimal, desirable and minimum. Noklus, Norwegian '
          'external quality assessment limit (ref. 17); CLIA, US Clinical Laboratory Improvement Amendments '
          'proficiency testing acceptance limits (ref. 18); Rili-BÄK, guideline of the German Medical Association '
          '(ref. 19). Regulatory and external quality assessment limits '
          'are shown for comparison only. –, no limit.\n')

# ---------- Table S9 retro per measurement + analyser deviation
rr = pd.read_csv(rv + '/ped_p2/results/table3_retro_wilson.csv')
rr['o'] = rr.analyte.map(lambda a: ORDER.index(a) if a in ORDER else 99); rr = rr.sort_values('o')
ci = lambda r, p: f'{100 * r[p + "_meas"]:.2f} ({100 * r[p + "_meas_lo"]:.2f}–{100 * r[p + "_meas_hi"]:.2f})'
rows = [['**All measurands**' if r.analyte == 'All' else nm(r.analyte), f'{int(r.n_results):,}'.replace(',', TS),
         f'{100 * r.expected_meas:.2f}', ci(r, 'B'), ci(r, 'C'), ci(r, 'D')] for _, r in rr.iterrows()]
md.append(PB + '# Table S9. Per-measurement rejection rates and analyser-level deviation\n')
md.append('**Table S9a. Per-measurement rejection rates**\n')
md.append(table(['Measurand', 'Results (n)', 'Expected (%)', 'Target in force (%)', 'Shared target re-centred (%)',
                 'Analyser-specific target (%)'], rows))
md.append('\n\nPercentage of individual control results outside the limits, with Wilson 95% CIs. Configurations as '
          'in Table 2 of the article.\n')
dv = pd.read_csv(rv + '/normality_and_figures/results/instrument_deviation_70948.csv')
dv['o'] = dv.analyte.map(ORDER.index); dv = dv.sort_values(['o', 'level', 'analyser'])
rows = []
for (a, lv), gg in dv.groupby(['analyte', 'level'], sort=False):
    dd = {r.analyser: f'{r.deviation_sd:+.2f}'.replace('-', '−') for _, r in gg.iterrows()}
    r0 = gg.iloc[0]
    rows.append([nm(a) if lv == 'L1' else '', lv, dd.get('XR1', '–'), dd.get('XR2', '–'), dd.get('XR3', '–'),
                 f'{r0.sd_defined_mean / r0.sd_pooled:.2f}'])
md.append('\n**Table S9b. Deviation of analyser means from the target in force**\n')
md.append(table(['Measurand', 'Level', 'XR1 (SD)', 'XR2 (SD)', 'XR3 (SD)', 'LIS SD / observed SD'], rows))
md.append('\n\nDeviation of each analyser\'s mean from the target held in the LIS, in units of the observed pooled '
          'within-analyser SD, averaged over control lots. LIS SD / observed SD, ratio of the SD defined in the LIS '
          'to the SD observed over the same months. –, measurand not measured on that analyser. LIS, laboratory '
          'information system.\n')

# ---------- Table S10 LIS excluded
b = pd.read_csv(R + '/data/beaker_defined_vs_observed.csv')
b = b[b.folder != 'NRBC#']
FM = {'Basophil': 'Basophils abs.', 'Hb': 'Hemoglobin', 'Htc': 'Hematocrit', 'Lymph': 'Lymphocytes abs.', 'MCH': 'MCH',
      'MCHC': 'MCHC', 'MCV': 'MCV', 'MPV': 'MPV', 'Mono': 'Monocytes abs.', 'Neutrophil': 'Neutrophils abs.',
      'PLT-F': 'Platelets fluorescent', 'PLT': 'Platelets', 'RBC': 'Erythrocytes', 'RDW': 'RDW-CV',
      'Ret-He': 'Reticulocyte hemoglobin', 'Retikulosit': 'Reticulocytes', 'WBC': 'Leukocytes', 'eos': 'Eosinophils abs.'}
b['an'] = b.folder.map(FM)
rr2 = rr.set_index('analyte')
rows = []; tot = 0; totinc = 0
for a in ORDER:
    s = b[b.an == a]
    byA = s.groupby('instrument').ekskludert.sum(); byL = s.groupby('level').ekskludert.sum()
    ex_ = int(s.ekskludert.sum()); inc = int(rr2.loc[a, 'n_results']); tot += ex_; totinc += inc
    rows.append([nm(a)] + [str(int(byA.get(x, 0))) for x in ['XR1', 'XR2', 'XR3']] +
                [str(int(byL.get(x, 0))) for x in ['L1', 'L2', 'L3']] + [str(ex_), f'{100 * ex_ / (inc + ex_):.2f}'])
rows.append(['**All measurands**'] + [str(int(b.groupby('instrument').ekskludert.sum().get(x, 0))) for x in ['XR1', 'XR2', 'XR3']] +
            [str(int(b.groupby('level').ekskludert.sum().get(x, 0))) for x in ['L1', 'L2', 'L3']] +
            [str(tot), f'{100 * tot / (totinc + tot):.2f}'])
md.append(PB + '# Table S10. Results excluded by the laboratory information system before export\n')
md.append(table(['Measurand', 'XR1', 'XR2', 'XR3', 'L1', 'L2', 'L3', 'Total (n)', '% of all results'], rows))
md.append(f'\n\nNumber of control results marked as excluded in the LIS during the study period, by analyser and '
          f'level; these results were not part of the export and could not be analysed. Percentage of included plus '
          f'excluded results. Total {tot} of ' + f'{totinc + tot:,}'.replace(',', TS) + f' ({100 * tot / (totinc + tot):.2f}%).\n')

# ---------- Figures
md.append(PB + '# Figure S1. Normal Q–Q plots of standardised control results\n')
md.append('![](figS1.png){width=16cm}\n')
md.append('Results standardised within analyser and control lot. Dashed line, identity.\n')
md.append(PB + '# Figure S2. Operating specifications for MCHC\n')
md.append('![](figS2.png){width=16cm}\n')
md.append('Operating specifications chart for MCHC against the minimum biological specification and the Noklus '
          'external quality assessment limit (10%), for single ±K SD rules with n = 2.\n')
md.append('\n' + ABBR + '\n')
open(OUT, 'w').write('\n'.join(md))
print('excluded', tot, totinc, 100 * tot / (totinc + tot), 'recomp', dmax_pfr, dmax_ped)
