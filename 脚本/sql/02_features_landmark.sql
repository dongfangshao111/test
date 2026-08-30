-- ============================================================
-- Optimized MIMIC-IV feature extraction, Landmark = :hours
-- Exposure windows use :hours; baseline RDW/CRP use first 24 h.
-- ============================================================

DROP TABLE IF EXISTS mdro_features_landmark;
CREATE TABLE mdro_features_landmark AS
WITH
htn AS (
    SELECT DISTINCT hadm_id, 1 AS htn
    FROM mimiciv_hosp.diagnoses_icd
    WHERE (icd_version = 9 AND (icd_code LIKE '401%' OR icd_code LIKE '402%' OR icd_code LIKE '403%'
             OR icd_code LIKE '404%' OR icd_code LIKE '405%'))
       OR (icd_version = 10 AND (icd_code LIKE 'I10%' OR icd_code LIKE 'I11%' OR icd_code LIKE 'I12%'
             OR icd_code LIKE 'I13%' OR icd_code LIKE 'I15%' OR icd_code LIKE 'I16%'))
),
abx AS (
    SELECT stay_id,
           CASE WHEN lower(antibiotic) LIKE '%meropenem%' OR lower(antibiotic) LIKE '%imipenem%'
                     OR lower(antibiotic) LIKE '%ertapenem%' OR lower(antibiotic) LIKE '%doripenem%'
                THEN 'carbapenem'
                WHEN lower(antibiotic) LIKE '%vancomycin%' THEN 'glycopeptide'
                WHEN lower(antibiotic) LIKE '%piperacillin%' OR lower(antibiotic) LIKE '%ampicillin%sulbactam%'
                     OR lower(antibiotic) LIKE '%amoxicillin%clavulan%' THEN 'penicillin_bl'
                WHEN lower(antibiotic) LIKE '%cefepime%' OR lower(antibiotic) LIKE '%ceftazidime%'
                     OR lower(antibiotic) LIKE '%ceftriaxone%' THEN 'cephalosporin_3_4'
                WHEN lower(antibiotic) LIKE '%cefazolin%' OR lower(antibiotic) LIKE '%cephalexin%' THEN 'cephalosporin_1_2'
                WHEN lower(antibiotic) LIKE '%ciprofloxacin%' OR lower(antibiotic) LIKE '%levofloxacin%' THEN 'fluoroquinolone'
                WHEN lower(antibiotic) LIKE '%gentamicin%' OR lower(antibiotic) LIKE '%tobramycin%'
                     OR lower(antibiotic) LIKE '%amikacin%' THEN 'aminoglycoside'
                WHEN lower(antibiotic) LIKE '%metronidazole%' THEN 'nitroimidazole'
                WHEN lower(antibiotic) LIKE '%linezolid%' THEN 'oxazolidinone'
                WHEN lower(antibiotic) LIKE '%clindamycin%' THEN 'lincosamide'
                WHEN lower(antibiotic) LIKE '%sulfameth%' OR lower(antibiotic) LIKE '%trimethoprim%' THEN 'folate'
                ELSE 'other'
           END AS abx_class,
           CASE WHEN lower(antibiotic) LIKE '%meropenem%' OR lower(antibiotic) LIKE '%imipenem%'
                     OR lower(antibiotic) LIKE '%vancomycin%' OR lower(antibiotic) LIKE '%piperacillin%'
                     OR lower(antibiotic) LIKE '%cefepime%' OR lower(antibiotic) LIKE '%ceftazidime%'
                     OR lower(antibiotic) LIKE '%linezolid%' OR lower(antibiotic) LIKE '%ertapenem%'
                THEN 1 ELSE 0 END AS broad,
           starttime, stoptime
    FROM mimiciv_derived.antibiotic
),
abx_sum AS (
    SELECT a.stay_id,
           count(DISTINCT a.abx_class) AS abx_n_class,
           max(a.broad) AS abx_broad,
           max(GREATEST(0, EXTRACT(EPOCH FROM (LEAST(a.stoptime, mc.intime + make_interval(hours => :hours)) - GREATEST(a.starttime, mc.intime)))/86400.0)) AS abx_max_days
    FROM abx a
    JOIN mdro_cohort_landmark mc ON a.stay_id = mc.stay_id
    WHERE a.starttime < mc.intime + make_interval(hours => :hours)
      AND a.stoptime > mc.intime
    GROUP BY a.stay_id
),
vent_sum AS (
    SELECT v.stay_id,
           sum(GREATEST(0, EXTRACT(EPOCH FROM (LEAST(v.endtime, mc.intime + make_interval(hours => :hours)) - GREATEST(v.starttime, mc.intime)))/86400.0)) AS vent_days
    FROM mimiciv_derived.ventilation v
    JOIN mdro_cohort_landmark mc ON v.stay_id = mc.stay_id
    WHERE v.starttime < mc.intime + make_interval(hours => :hours)
      AND v.endtime > mc.intime
    GROUP BY v.stay_id
),
cvc_sum AS (
    SELECT il.stay_id,
           sum(GREATEST(0, EXTRACT(EPOCH FROM (LEAST(il.endtime, mc.intime + make_interval(hours => :hours)) - GREATEST(il.starttime, mc.intime)))/86400.0)) AS cvc_days
    FROM mimiciv_derived.invasive_line il
    JOIN mdro_cohort_landmark mc ON il.stay_id = mc.stay_id
    WHERE il.line_type IN ('Multi Lumen','PICC','Cordis/Introducer','Sheath (Venous)','Portacath','Hickman','Midline','PA','Continuous Cardiac Output PA','Dialysis','Triple Introducer','AVA','RIC')
      AND il.starttime < mc.intime + make_interval(hours => :hours)
      AND il.endtime > mc.intime
    GROUP BY il.stay_id
),
crp_24 AS (
    SELECT cbc.hadm_id, max(cbc.crp) AS crp_max
    FROM mimiciv_derived.inflammation cbc
    JOIN mdro_cohort_landmark mc ON cbc.hadm_id = mc.hadm_id
    WHERE cbc.charttime BETWEEN mc.intime AND mc.intime + INTERVAL '24 hours'
    GROUP BY cbc.hadm_id
),
rdw_24 AS (
    SELECT cbc.hadm_id, max(cbc.rdw) AS rdw_max
    FROM mimiciv_derived.complete_blood_count cbc
    JOIN mdro_cohort_landmark mc ON cbc.hadm_id = mc.hadm_id
    WHERE cbc.charttime BETWEEN mc.intime AND mc.intime + INTERVAL '24 hours'
    GROUP BY cbc.hadm_id
)
SELECT
    mc.stay_id, mc.subject_id, mc.hadm_id,
    mc.age, mc.gender, mc.adm_category, mc.surg_type,
    mc.mdro_flag, mc.mdro_days, mc.icu_los_days,
    ap.apsiii,
    ch.charlson_comorbidity_index AS charlson,
    COALESCE(ht.htn, 0) AS htn,
    CASE WHEN ch.diabetes_without_cc = 1 OR ch.diabetes_with_cc = 1 THEN 1 ELSE 0 END AS diabetes,
    fl.wbc_max, fl.hemoglobin_min, fl.platelets_min, fl.albumin_min,
    fl.bun_max, fl.creatinine_max, fl.glucose_max,
    rd.rdw_max,
    bg.lactate_max,
    cr.crp_max,
    vs.heart_rate_mean, vs.mbp_mean, vs.resp_rate_mean, vs.temperature_max, vs.spo2_mean,
    COALESCE(vt.vent_days, 0) AS vent_days,
    COALESCE(cv.cvc_days, 0) AS cvc_days,
    COALESCE(ax.abx_n_class, 0) AS abx_n_class,
    COALESCE(ax.abx_broad, 0) AS abx_broad,
    COALESCE(ax.abx_max_days, 0) AS abx_max_days
FROM mdro_cohort_landmark mc
LEFT JOIN mimiciv_derived.apsiii ap ON mc.stay_id = ap.stay_id
LEFT JOIN mimiciv_derived.charlson ch ON mc.hadm_id = ch.hadm_id
LEFT JOIN htn ht ON mc.hadm_id = ht.hadm_id
LEFT JOIN mimiciv_derived.first_day_lab fl ON mc.stay_id = fl.stay_id
LEFT JOIN rdw_24 rd ON mc.hadm_id = rd.hadm_id
LEFT JOIN mimiciv_derived.first_day_bg_art bg ON mc.stay_id = bg.stay_id
LEFT JOIN crp_24 cr ON mc.hadm_id = cr.hadm_id
LEFT JOIN mimiciv_derived.first_day_vitalsign vs ON mc.stay_id = vs.stay_id
LEFT JOIN vent_sum vt ON mc.stay_id = vt.stay_id
LEFT JOIN cvc_sum cv ON mc.stay_id = cv.stay_id
LEFT JOIN abx_sum ax ON mc.stay_id = ax.stay_id;

SELECT count(*) AS n, sum(mdro_flag) AS mdro,
       sum(CASE WHEN crp_max IS NULL THEN 1 ELSE 0 END) AS crp_missing,
       sum(CASE WHEN lactate_max IS NULL THEN 1 ELSE 0 END) AS lactate_missing
FROM mdro_features_landmark;
