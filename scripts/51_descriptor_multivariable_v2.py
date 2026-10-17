#!/usr/bin/env python3
"""
51_descriptor_multivariable_v2.py — 監査指摘への対応：交差検証の妥当性を確保した多変量解析

47_ の問題（監査指摘3）
  ・winsorize を全データで行ってから交差検証していた（前処理リーク）
  ・患者単位でまとめず、同一患者の複数ビューが訓練と検証に分かれうる
  ・fold が層化されていない
  ・「95%範囲」を信頼区間のように提示していた
  ・形の群を足しても改善しないことを、対応のある検定で示していない

本スクリプト
  ・winsorize と標準化を **fold 内（訓練データのみ）** で決める
  ・**患者単位**で分割（CBIS の病変IDから患者IDを取り出す）
  ・層化（各 fold の陽性割合を保つ）
  ・不確実性は患者ブートストラップで評価
  ・形の群の増分価値を、同一の分割で得た予測値の **対応のある AUC 差**で検定

出力: descriptor_multivariable_v2.csv / .md
"""
import os, csv, re, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RNG = np.random.default_rng(20260816)
N_REP, K_FOLD, N_BOOT = 20, 5, 2000

GROUPS = {
    'shape': ['elong_med', 'elong_cv', 'solid_med', 'monomorphism_index',
              'size_cv', 'size_entropy', 'size_p90_p50'],
    'size': ['size_med', 'diam_med'],
    'count': ['n_particles', 'cluster_spread_mm', 'particle_density_per_mm2'],
    'contrast': ['contrast_med', 'cnr_med', 'contrast_cv', 'sharp_med'],
}
COMBOS = [('shape', ('shape',)),
          ('size+count', ('size', 'count')),
          ('contrast', ('contrast',)),
          ('size+count+contrast', ('size', 'count', 'contrast')),
          ('all (adds shape)', ('shape', 'size', 'count', 'contrast'))]
PAIRS = [('FINE_LINEAR_BRANCHING', 'PLEOMORPHIC', 'Fine-linear-branching vs pleomorphic'),
         ('PUNCTATE', 'PLEOMORPHIC', 'Punctate vs pleomorphic'),
         ('AMORPHOUS', 'PLEOMORPHIC', 'Amorphous vs pleomorphic')]


def fit_logistic(X, y, lam=1.0, iters=60):
    n, p = X.shape
    Xb = np.hstack([np.ones((n, 1)), X])
    w = np.zeros(p + 1)
    P = np.eye(p + 1) * lam
    P[0, 0] = 0.0
    for _ in range(iters):
        eta = np.clip(Xb @ w, -30, 30)
        mu = 1 / (1 + np.exp(-eta))
        s = np.clip(mu * (1 - mu), 1e-6, None)
        z = eta + (y - mu) / s
        try:
            w_new = np.linalg.solve(Xb.T @ (Xb * s[:, None]) + P, Xb.T @ (s * z))
        except np.linalg.LinAlgError:
            break
        if np.max(np.abs(w_new - w)) < 1e-7:
            return w_new
        w = w_new
    return w


def predict(X, w):
    return 1 / (1 + np.exp(-np.clip(np.hstack([np.ones((len(X), 1)), X]) @ w, -30, 30)))


def auc(y, s):
    pos, neg = s[y == 1], s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    v = np.concatenate([pos, neg])
    order = np.argsort(v)
    ranks = np.empty(len(v), float)
    ranks[order] = np.arange(1, len(v) + 1)
    for u in np.unique(v):
        m = v == u
        if m.sum() > 1:
            ranks[m] = ranks[m].mean()
    return (ranks[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def grouped_stratified_folds(groups, y, k, rng):
    """患者単位・層化した fold を返す。"""
    uniq = np.unique(groups)
    # 患者ごとの陽性割合で層化してから患者を配分
    frac = np.array([y[groups == g].mean() for g in uniq])
    order = np.argsort(frac + rng.uniform(0, 1e-6, len(uniq)))
    assign = {}
    for i, gi in enumerate(order):
        assign[uniq[gi]] = i % k
    fold_of = np.array([assign[g] for g in groups])
    return [np.where(fold_of == f)[0] for f in range(k)]


def cv_scores(X, y, groups, rng):
    """fold 内で前処理を決める交差検証。全症例の held-out 予測値を返す。"""
    scores = np.full(len(y), np.nan)
    for f in grouped_stratified_folds(groups, y, K_FOLD, rng):
        tr = np.setdiff1d(np.arange(len(y)), f)
        if len(np.unique(y[tr])) < 2 or len(f) == 0:
            continue
        lo = np.percentile(X[tr], 1, axis=0)
        hi = np.percentile(X[tr], 99, axis=0)
        Xtr = np.clip(X[tr], lo, hi)
        Xte = np.clip(X[f], lo, hi)          # 訓練 fold の閾値のみを使う
        mu, sd = Xtr.mean(0), Xtr.std(0)
        sd[sd == 0] = 1
        w = fit_logistic((Xtr - mu) / sd, y[tr])
        scores[f] = predict((Xte - mu) / sd, w)
    return scores


def boot_ci(y, s, groups, n_boot=N_BOOT):
    """患者単位ブートストラップによる AUC の信頼区間。"""
    uniq = np.unique(groups)
    idx_by_g = {g: np.where(groups == g)[0] for g in uniq}
    out = []
    for _ in range(n_boot):
        gs = RNG.choice(uniq, len(uniq), replace=True)
        idx = np.concatenate([idx_by_g[g] for g in gs])
        if len(np.unique(y[idx])) < 2:
            continue
        a = auc(y[idx], s[idx])
        if np.isfinite(a):
            out.append(a)
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def main():
    # 第3回監査対応：CBIS の ROI は「病変×撮影方向」なので、52番で病変単位に集約した表を使う
    src = os.path.join(HERE, 'cbis_lesion_morphometry.csv')
    if not os.path.exists(src):
        src = os.path.join(HERE, '..', 'results', 'cbis_lesion_morphometry.csv')
    rows = list(csv.DictReader(open(src)))
    res, lines = [], [
        '# Multivariable prediction of descriptor class — leakage-controlled reanalysis', '',
        'Patient-grouped, stratified five-fold cross-validation repeated 20 times. Winsorisation '
        'and standardisation are fitted **within each training fold**. Confidence intervals are '
        'patient-level bootstrap (2,000 resamples) of the held-out predictions. Incremental value '
        'of the shape family is tested on paired held-out predictions from the same folds.', '']

    for A, B, title in PAIRS:
        sub = [r for r in rows if r['calc_type'].strip().upper() in (A, B)]
        y_all = np.array([1.0 if r['calc_type'].strip().upper() == A else 0.0 for r in sub])
        pat = np.array([r['patient_id'] for r in sub])
        lines += ['', f'## {title}', '',
                  '| Feature set | features | lesions | patients | CV AUC | 95% CI (patient bootstrap) |',
                  '|---|---:|---:|---:|---:|---|']
        held = {}
        for label, gnames in COMBOS:
            keys = [k for g in gnames for k in GROUPS[g]]
            M = []
            for r in sub:
                row = []
                for k in keys:
                    try:
                        row.append(float(r[k]))
                    except (KeyError, TypeError, ValueError):
                        row.append(np.nan)
                M.append(row)
            M = np.array(M, float)
            ok = np.all(np.isfinite(M), axis=1)
            if ok.sum() < 60 or y_all[ok].sum() < 15 or (1 - y_all[ok]).sum() < 15:
                continue
            X, y, g = M[ok], y_all[ok], pat[ok]
            reps = []
            score_sum = np.zeros(len(y))
            score_n = np.zeros(len(y))
            fold_fracs = []
            for rep in range(N_REP):
                for fi in grouped_stratified_folds(g, y, K_FOLD,
                                                   np.random.default_rng(20260816 + rep)):
                    if len(fi):
                        fold_fracs.append(float(y[fi].mean()))
            fold_lo, fold_hi = float(np.min(fold_fracs)), float(np.max(fold_fracs))
            for rep in range(N_REP):
                s = cv_scores(X, y, g, np.random.default_rng(20260816 + rep))
                fin = np.isfinite(s)
                score_sum[fin] += s[fin]
                score_n[fin] += 1
                a = auc(y[fin], s[fin])
                if np.isfinite(a):
                    reps.append(a)
            mean_score = np.where(score_n > 0, score_sum / np.maximum(score_n, 1), np.nan)
            fin = np.isfinite(mean_score)
            # 点推定と CI と増分検定を同一の推定対象（反復平均した held-out 予測の AUC）に揃える
            a_mean = float(auc(y[fin], mean_score[fin]))
            a_reps = float(np.mean(reps))
            lo, hi = boot_ci(y[fin], mean_score[fin], g[fin])
            held[label] = (y[fin], mean_score[fin], g[fin], ok)
            res.append(dict(comparison=title, feature_set=label, n_features=len(keys),
                            n=int(ok.sum()), n_patients=int(len(np.unique(g))),
                            auc=a_mean, ci_lo=lo, ci_hi=hi, auc_mean_of_repeats=a_reps,
                            fold_pos_frac_min=fold_lo, fold_pos_frac_max=fold_hi,
                            overall_pos_frac=float(y.mean())))
            lines.append(f'| {label} | {len(keys)} | {int(ok.sum())} | {len(np.unique(g))} | '
                         f'{a_mean:.3f} | {lo:.3f}–{hi:.3f} |')

        # 形の群の増分価値：同じ症例集合で対応のある AUC 差
        if 'size+count+contrast' in held and 'all (adds shape)' in held:
            y1, s1, g1, ok1 = held['size+count+contrast']
            y2, s2, g2, ok2 = held['all (adds shape)']
            common = ok1 & ok2
            i1 = np.where(common[ok1])[0] if len(y1) == ok1.sum() else None
            if i1 is not None and len(y1) == ok1.sum() and len(y2) == ok2.sum():
                yy = y_all[common]
                a_base = auc(yy, s1[common[ok1]])
                a_full = auc(yy, s2[common[ok2]])
                gg = pat[common]
                uniq = np.unique(gg)
                idx_by_g = {g: np.where(gg == g)[0] for g in uniq}
                diffs = []
                for _ in range(N_BOOT):
                    gs = RNG.choice(uniq, len(uniq), replace=True)
                    idx = np.concatenate([idx_by_g[g] for g in gs])
                    if len(np.unique(yy[idx])) < 2:
                        continue
                    d = auc(yy[idx], s2[common[ok2]][idx]) - auc(yy[idx], s1[common[ok1]][idx])
                    if np.isfinite(d):
                        diffs.append(d)
                dlo, dhi = np.percentile(diffs, [2.5, 97.5])
                p2 = 2 * min((np.array(diffs) <= 0).mean(), (np.array(diffs) >= 0).mean())
                lines += ['', f'Incremental value of the shape family on the same lesions '
                          f'(n = {int(common.sum())}): AUC {a_base:.3f} → {a_full:.3f}, '
                          f'difference {a_full-a_base:+.3f} '
                          f'(95% CI {dlo:+.3f} to {dhi:+.3f}, bootstrap p = {p2:.3f}).']
                res.append(dict(comparison=title, feature_set='INCREMENT shape', n_features=0,
                                n=int(common.sum()), n_patients=int(len(uniq)),
                                auc=a_full - a_base, ci_lo=float(dlo), ci_hi=float(dhi)))

    with open(os.path.join(HERE, 'descriptor_multivariable_v2.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(res[0].keys()))
        w.writeheader(); w.writerows(res)
    open(os.path.join(HERE, 'descriptor_multivariable_v2.md'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
