/**
 * PepGauge — Scientific Graphics, Interactive ADMET Map & Modification Templates.
 * Zero external CDNs; respects Light/Dark CSS variables.
 */

import { escapeHtml } from "./charts.js?v=1.32";
import { t } from "./i18n.js?v=1.15";

// ==================== 1. HERO CANVAS NO-OP (EDITORIAL FLAT STAGE) ====================
export function setHeroCanvasPaused() {
  // Intentionally disabled in editorial redesign: keeps static flat hero stage.
}

export function initHeroMolecularCanvas() {
  // Intentionally disabled in editorial redesign: preserves DOM hook without CPU/GPU animation.
  return;
}

// ==================== 2. STATIC KPI FORMATTER ====================
export function animateKpiValue(el, targetNum, { suffix = "" } = {}) {
  if (!el || targetNum == null || Number.isNaN(Number(targetNum))) return;
  el.textContent = `${Math.round(Number(targetNum)).toLocaleString()}${suffix}`;
}

// ==================== 3. IMMEDIATE SECTION VISIBILITY ====================
export function initScrollReveals() {
  document.querySelectorAll(".reveal-on-scroll").forEach((el) => el.classList.add("is-visible"));
}

// ==================== 4. QUICK MODIFICATION TEMPLATE HELPER ====================
export const MOD_TEMPLATES = [
  {
    id: "c18_diacid",
    badge: "C18 Diacid",
    tone: "amber",
    title_zh: "C18 脂肪二酸长效修饰",
    title_en: "C18 Fatty Diacid Lipidation",
    desc_zh: "白蛋白可逆结合 · 周给药半衰期窗口 (Semaglutide)",
    desc_en: "Albumin-binding weekly anchor (Semaglutide)",
    query: "Semaglutide",
    pkContext: "human_sc",
  },
  {
    id: "c20_aib",
    badge: "C20 + 2×Aib",
    tone: "amber",
    title_zh: "C20 二酸 + Aib 抗酶解",
    title_en: "C20 Diacid + Aib Protection",
    desc_zh: "DPP-4 抗降解 + 超长白蛋白结合 (Tirzepatide)",
    desc_en: "DPP-4 resistant dual incretin (Tirzepatide)",
    query: "Tirzepatide",
    pkContext: "human_sc",
  },
  {
    id: "nme_macrocycle",
    badge: "7× N-Me Ring",
    tone: "cobalt",
    title_zh: "N-甲基化透膜大环肽",
    title_en: "N-Methylated Macrocycle",
    desc_zh: "33 原子大环屏蔽氢键 · 提升口服/膜渗透 (Cyclosporine A)",
    desc_en: "33-atom shielded macrocycle (Cyclosporine A)",
    query: "Cyclosporine A",
    pkContext: "human_po",
  },
  {
    id: "echinocandin_lipo",
    badge: "Echinocandin",
    tone: "emerald",
    title_zh: "棘白菌素环脂肽骨架",
    title_en: "Echinocandin Cyclic Lipopeptide",
    desc_zh: "芳环脂尾 + 六肽大环 · 强效抗念珠菌 (Micafungin)",
    desc_en: "Isoxazole lipophilic tail macrocycle (Micafungin)",
    query: "Micafungin",
    pkContext: "human_plasma",
  },
  {
    id: "disulfide_knot",
    badge: "Disulfide S–S",
    tone: "violet",
    title_zh: "二硫键刚性环肽",
    title_en: "Disulfide-Bridged Cyclic Peptide",
    desc_zh: "构象刚性化 + 抗蛋白酶解 (Octreotide)",
    desc_en: "Conformational lock against proteolysis (Octreotide)",
    query: "Octreotide",
    pkContext: "human_sc",
  },
  {
    id: "amphipathic_amp",
    badge: "α-Helix AMP",
    tone: "teal",
    title_zh: "两亲阳离子抗菌螺旋肽",
    title_en: "Amphipathic α-Helical AMP",
    desc_zh: "23-AA 标准序列 · 全 18 项 ESKAPE 抗菌谱 (Magainin 2)",
    desc_en: "23-AA canonical sequence · 18 ESKAPE endpoints",
    query: "GIGKFLHSAKKFGKAFVGEIMNS",
    pkContext: "human_plasma",
  },
];

export function renderModTemplateGrid(containerEl, lang, onSelect) {
  if (!containerEl) return;
  containerEl.innerHTML = MOD_TEMPLATES.map(
    (tpl) => `
      <button type="button" class="mod-tpl-card" data-tpl-id="${escapeHtml(tpl.id)}">
        <div class="mod-tpl-top">
          <span class="mod-tpl-name">${escapeHtml(lang === "zh" ? tpl.title_zh : tpl.title_en)}</span>
          <span class="mod-badge tone-${escapeHtml(tpl.tone)}">${escapeHtml(tpl.badge)}</span>
        </div>
        <div class="mod-tpl-desc">${escapeHtml(lang === "zh" ? tpl.desc_zh : tpl.desc_en)}</div>
      </button>`
  ).join("");

  containerEl.querySelectorAll(".mod-tpl-card").forEach((btn) => {
    btn.addEventListener("click", () => {
      const tpl = MOD_TEMPLATES.find((x) => x.id === btn.dataset.tplId);
      if (tpl && typeof onSelect === "function") onSelect(tpl);
    });
  });
}

// ==================== 5. INLINE SCIENTIFIC SVG LOADER ====================
export async function loadInlineSvgAsset(url, hostEl) {
  if (!hostEl) return null;
  const delays = [0, 400, 1000];
  for (let attempt = 0; attempt < delays.length; attempt++) {
    if (delays[attempt] > 0) {
      await new Promise((r) => setTimeout(r, delays[attempt]));
    }
    try {
      const res = await fetch(url);
      if (!res.ok) {
        if (res.status >= 502 && res.status <= 504 && attempt < delays.length - 1) continue;
        return null;
      }
      const svgText = await res.text();
      hostEl.innerHTML = svgText;
      return hostEl.querySelector("svg");
    } catch (err) {
      if (attempt === delays.length - 1) {
        console.error("Failed to inline SVG:", url, err);
        return null;
      }
    }
  }
  return null;
}

// ==================== 6. INTERACTIVE HUMAN ADMET MAP DATA & RENDERER ====================
export const ADMET_HOTSPOTS = {
  pk: {
    id: "pk",
    tone: "amber",
    colorVar: "var(--amber)",
    badge_zh: "白蛋白结合与循环滞留",
    badge_en: "Albumin Binding & Circulation",
    title_zh: "长效脂化半衰期与血浆蛋白结合",
    title_en: "Albumin-Anchored Half-Life (T½) & PPB",
    desc_zh: "融合给药途径路由与 C14–C20 脂肪酸白蛋白结合机制锚定，在 16 个临床多肽纯 ML 半衰期上达到 Spearman 0.894 与对数 R² 0.771。",
    desc_en: "Combines route-aware PK modeling with C14–C20 fatty-acylation anchoring, achieving Pure-ML Spearman 0.894 and R² 0.771 across 16 clinical peptides.",
    endpoints: ["half_life_reg", "half_life_cls", "PPB"],
    sampleQuery: "Semaglutide",
    sampleLabel_zh: "司美格鲁肽 (Semaglutide)",
    sampleLabel_en: "Semaglutide (C18 Diacid)",
    highlightStat: (epMap, c17, lang) => {
      const sp = c17?.non_circular_separation?.pure_ml_all_16?.spearman ?? c17?.half_life_pure_ml_route_matched_log10?.spearman;
      return sp != null
        ? lang === "zh"
          ? `16 药 ρ ${Number(sp).toFixed(3)}`
          : `16-Case ρ ${Number(sp).toFixed(3)}`
        : lang === "zh"
          ? "16 药 ρ 0.894"
          : "16-Case ρ 0.894";
    },
  },
  gut: {
    id: "gut",
    tone: "cobalt",
    colorVar: "var(--cobalt)",
    badge_zh: "消化道吸收与跨膜屏障",
    badge_en: "GI Absorption & Membrane Crossing",
    title_zh: "膜渗透（PAMPA / Caco-2）与 P-gp 外排",
    title_en: "Membrane Permeability & Efflux Ratio",
    desc_zh: "精准刻画大环肽氢键屏蔽、N-甲基化与亲脂平衡对被动扩散、肠上皮渗透及主动外排比的影响。",
    desc_en: "Captures macrocycle hydrogen-bond shielding, N-methylation, and lipophilicity driving passive diffusion, Caco-2 transport, and P-gp efflux.",
    endpoints: ["Caco2", "PAMPA", "efflux_ratio", "RRCK", "MDCK"],
    sampleQuery: "Cyclosporine A",
    sampleLabel_zh: "环孢素 A (Cyclosporine A)",
    sampleLabel_en: "Cyclosporine A (Macrocycle)",
    highlightStat: (epMap) => {
      const v = epMap.get("Caco2")?.holdout_score_v33;
      return v != null ? `Caco-2 ρ ${Number(v).toFixed(3)}` : "Caco-2 ρ 0.853";
    },
  },
  bbb: {
    id: "bbb",
    tone: "violet",
    colorVar: "var(--violet)",
    badge_zh: "中枢神经系统屏障",
    badge_en: "Central Nervous System Barrier",
    title_zh: "血脑屏障透过概率 (BBB)",
    title_en: "Blood-Brain Barrier Penetration (BBB)",
    desc_zh: "基于严格骨架聚类留出与 Platt 校准概率，识别神经多肽入脑潜力与外周限制性大分子特征。",
    desc_en: "Calibrated BBB penetration probability under strict cluster holdout to distinguish CNS-active neuropeptides from peripherally restricted leads.",
    endpoints: ["BBB"],
    sampleQuery: "Octreotide",
    sampleLabel_zh: "奥曲肽 (Octreotide)",
    sampleLabel_en: "Octreotide (Disulfide Cyclic)",
    highlightStat: (epMap) => {
      const v = epMap.get("BBB")?.holdout_score_v33;
      return v != null ? `ROC ${Number(v).toFixed(3)}` : "ROC 0.899";
    },
  },
  clearance: {
    id: "clearance",
    tone: "teal",
    colorVar: "var(--teal)",
    badge_zh: "系统清除、分布与溶解平衡",
    badge_en: "Systemic Clearance, Vd & Solubility",
    title_zh: "肝肾清除 (CL)、分布容积 (Vd) 与理化溶解",
    title_en: "Clearance (CL), Volume of Dist. (Vd) & LogD",
    desc_zh: "联合评估体清除率、组织分布容积、生物利用度 F、LogD7.4 与水溶性，并同步给出 80% 适用域分层经验区间。",
    desc_en: "Jointly profiles systemic clearance, distribution volume, bioavailability (F), LogD7.4, and aqueous solubility with 80% AD-stratified empirical intervals.",
    endpoints: ["CL_per_kg", "Vd_per_kg", "F", "LogD7.4", "solubility_cls", "solubility_reg"],
    sampleQuery: "Leuprolide",
    sampleLabel_zh: "亮丙瑞林 (Leuprolide)",
    sampleLabel_en: "Leuprolide (GnRH Peptide)",
    highlightStat: (epMap) => {
      const v = epMap.get("CL_per_kg")?.holdout_score_v33;
      return v != null ? `CL/kg ρ ${Number(v).toFixed(3)}` : "CL/kg ρ 0.832";
    },
  },
  safety: {
    id: "safety",
    tone: "rose",
    colorVar: "var(--rose)",
    badge_zh: "血液相容性与细胞毒窗口",
    badge_en: "Hemocompatibility & Cytotoxicity",
    title_zh: "红细胞溶血 (HC50 / MHC) 与哺乳动物细胞毒",
    title_en: "RBC Hemolysis (HC50/MHC) & Cytotoxicity",
    desc_zh: "支持人/马/鼠红细胞物种路由与右删失 AFT/Tobit 建模，在 17 个临床上市多肽上保持 0/17 溶血误报。",
    desc_en: "Species-aware RBC routing (human/horse/mouse) with right-censored AFT/Tobit diagnostics — zero false positives (0/17) on FDA clinical peptides.",
    endpoints: ["overall_peptide_toxicity", "cytotoxicity_cls", "hemolysis_cls", "hemolysis_HC50", "cytotoxicity_CC50", "hemolysis_MHC"],
    sampleQuery: "Micafungin",
    sampleLabel_zh: "米卡芬净 (Micafungin)",
    sampleLabel_en: "Micafungin (Echinocandin)",
    highlightStat: (epMap, c17, lang) => {
      const fp = c17?.hemolysis_false_positive_check?.n_drugs_gt_0_50 ?? 0;
      return lang === "zh" ? `${fp}/17 临床误报` : `${fp}/17 Clinical FP`;
    },
  },
  micro: {
    id: "micro",
    tone: "emerald",
    colorVar: "var(--emerald)",
    badge_zh: "Tier 2 · 18 项独立病原谱",
    badge_en: "Tier 2 · 18 Pathogen Endpoints",
    title_zh: "ESKAPE 耐药菌 MIC、杀菌 MBC 与抗生物膜",
    title_en: "ESKAPE MIC, Bactericidal MBC & Anti-Biofilm",
    desc_zh: "严格按菌种拆分大肠杆菌、金葡菌、肺克菌、鲍曼不动杆菌、白色念珠菌 MIC/MBC/MFC 及生物膜抑制与清除浓度。",
    desc_en: "Species-pure antimicrobial suite spanning ESKAPE pathogens, fungal C. albicans MIC/MFC, bactericidal MBC, and biofilm MBIC/MBEC.",
    endpoints: ["MIC_L_monocytogenes", "MIC_C_albicans", "MBC_P_aeruginosa", "MIC_E_faecium", "MIC_E_coli", "MIC_K_pneumoniae"],
    sampleQuery: "Magainin 2",
    sampleLabel_zh: "爪蟾抗菌肽 (Magainin 2)",
    sampleLabel_en: "Magainin 2 (23-AA AMP)",
    highlightStat: (epMap, c17, lang) => {
      const t2Cnt = Array.from(epMap.values()).filter((e) => e.tier === 2).length || 18;
      return lang === "zh" ? `${t2Cnt} 病原体端点` : `${t2Cnt} Pathogen EPs`;
    },
  },
};

export function syncAdmetSvgStats(mapRoot, catalogData, lang) {
  if (!mapRoot) return;
  const epMap = new Map(((catalogData && catalogData.endpoints) || []).map((e) => [e.endpoint, e]));
  const c17 = (catalogData && catalogData.case17_scorecard) || {};
  Object.values(ADMET_HOTSPOTS).forEach((hs) => {
    const statEl = mapRoot.querySelector(`[data-svg-stat="${hs.id}"]`);
    if (statEl && typeof hs.highlightStat === "function") {
      statEl.textContent = hs.highlightStat(epMap, c17, lang);
    }
  });
}

export function renderAdmetHotspotDetail(containerEl, hotspotId, catalogData, lang, onRunSample) {
  if (!containerEl) return;
  const hs = ADMET_HOTSPOTS[hotspotId] || ADMET_HOTSPOTS.pk;
  const epMap = new Map((catalogData?.endpoints || []).map((e) => [e.endpoint, e]));

  const rowsHtml = hs.endpoints
    .map((epKey) => {
      const e = epMap.get(epKey);
      const name = e ? (lang === "zh" ? e.display_zh : e.display_en) : epKey;
      const metricTag = e?.kind === "classification" ? "ROC-AUC" : "Spearman ρ";
      const val = e?.holdout_score_v33 != null ? Number(e.holdout_score_v33).toFixed(3) : "—";
      const pct = e?.holdout_score_v33 != null ? Math.max(12, Math.min(100, Math.round(Number(e.holdout_score_v33) * 100))) : 50;
      const nHo = e?.n_holdout != null ? `n=${e.n_holdout.toLocaleString()}` : "";
      return `
        <div class="admet-ep-row">
          <div class="admet-ep-info">
            <span class="admet-ep-name">${escapeHtml(name)}</span>
            <span class="admet-ep-meta mono">${escapeHtml(epKey)}${nHo ? ` · ${nHo}` : ""}</span>
          </div>
          <div class="admet-ep-score-wrap">
            <div class="admet-ep-bar"><div class="admet-ep-bar-fill" style="width:${pct}%;background:${hs.colorVar};"></div></div>
            <span class="admet-ep-val mono" title="${escapeHtml(metricTag)}">${escapeHtml(metricTag === "ROC-AUC" ? "AUC " : "ρ ")}${val}</span>
          </div>
        </div>`;
    })
    .join("");

  const sampleLbl = lang === "zh" ? hs.sampleLabel_zh : hs.sampleLabel_en;

  containerEl.innerHTML = `
    <div class="admet-detail-inner" data-active-hotspot="${escapeHtml(hs.id)}">
      <div class="admet-detail-top">
        <span class="mod-badge tone-${escapeHtml(hs.tone)}">${escapeHtml(lang === "zh" ? hs.badge_zh : hs.badge_en)}</span>
        <span class="admet-ho-pill mono">${escapeHtml(t(lang, "admet_ho_label"))}</span>
      </div>
      <h3 class="admet-detail-title">${escapeHtml(lang === "zh" ? hs.title_zh : hs.title_en)}</h3>
      <p class="admet-detail-desc">${escapeHtml(lang === "zh" ? hs.desc_zh : hs.desc_en)}</p>

      <div class="admet-ep-head">${escapeHtml(t(lang, "admet_ep_header"))}</div>
      <div class="admet-ep-list">${rowsHtml}</div>

      <div class="admet-detail-footer">
        <button type="button" class="btn-primary admet-run-btn" data-sample-query="${escapeHtml(hs.sampleQuery)}">
          <span>${escapeHtml(t(lang, "admet_run_sample"))} · ${escapeHtml(sampleLbl)}</span>
          <span aria-hidden="true">→</span>
        </button>
      </div>
    </div>`;

  containerEl.querySelector(".admet-run-btn")?.addEventListener("click", () => {
    if (typeof onRunSample === "function") onRunSample(hs.sampleQuery);
  });
}
