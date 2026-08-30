-- ============================================================
-- Optimized MIMIC-IV cohort, Landmark = :hours
-- Includes MDR-PA / MDR-AB in the MDRO outcome.
-- Run with: psql -v hours=48 -v search_path=mdro_opt
-- ============================================================

DROP TABLE IF EXISTS mdro_cohort_landmark;
CREATE TABLE mdro_cohort_landmark AS
WITH
first_icu AS (
    SELECT i.stay_id, i.subject_id, i.hadm_id, i.intime, i.outtime,
           row_number() OVER (PARTITION BY i.subject_id ORDER BY i.intime) AS rn
    FROM mimiciv_icu.icustays i
),
surg AS (
    SELECT hadm_id,
        CASE
            WHEN (icd_version = 9 AND substr(icd_code,1,2) BETWEEN '42' AND '54')
              OR (icd_version = 10 AND substr(icd_code,2,1) IN ('D','F')) THEN 'abdominal'
            WHEN (icd_version = 9 AND substr(icd_code,1,2) BETWEEN '35' AND '39')
              OR (icd_version = 10 AND substr(icd_code,2,1) = '2') THEN 'cardiac'
            WHEN (icd_version = 9 AND substr(icd_code,1,2) BETWEEN '76' AND '84')
              OR (icd_version = 10 AND substr(icd_code,2,1) IN ('K','L','M','N','P','Q','R','S')) THEN 'orthopedic'
            ELSE 'other'
        END AS surg_type
    FROM mimiciv_hosp.procedures_icd
    WHERE (icd_version = 9 AND icd_code ~ '^([0-7][0-9]|8[0-6])')
       OR (icd_version = 10 AND icd_code ~ '^0')
),
surg_priority AS (
    SELECT hadm_id, surg_type,
           row_number() OVER (PARTITION BY hadm_id ORDER BY
             CASE surg_type WHEN 'abdominal' THEN 1 WHEN 'cardiac' THEN 2 WHEN 'orthopedic' THEN 3 ELSE 4 END) rn
    FROM (SELECT DISTINCT hadm_id, surg_type FROM surg) s
),
mdr_pa_ab AS (
    SELECT hadm_id, chartdate, charttime, spec_type_desc
    FROM (
        SELECT me.hadm_id, me.chartdate, me.charttime, me.spec_type_desc,
               COUNT(DISTINCT CASE
                   WHEN me.ab_name IN ('GENTAMICIN','TOBRAMYCIN','AMIKACIN') THEN 'aminoglycoside'
                   WHEN me.ab_name IN ('MEROPENEM','IMIPENEM','ERTAPENEM') THEN 'carbapenem'
                   WHEN me.ab_name IN ('CEFTRIAXONE','CEFTAZIDIME','CEFEPIME') THEN 'cephalosporin'
                   WHEN me.ab_name IN ('CIPROFLOXACIN','LEVOFLOXACIN') THEN 'fluoroquinolone'
                   WHEN me.ab_name IN ('PIPERACILLIN/TAZO','AMPICILLIN/SULBACTAM') THEN 'penicillin_bl'
                   WHEN me.ab_name = 'PIPERACILLIN' THEN 'antipseud_pen'
                   WHEN me.ab_name = 'AZTREONAM' THEN 'monobactam'
                   WHEN me.ab_name = 'COLISTIN' THEN 'polymyxin'
               END) AS n_resist_class
        FROM mimiciv_hosp.microbiologyevents me
        WHERE me.interpretation = 'R'
          AND (me.org_name LIKE 'PSEUDOMONAS AERUGINOSA%'
               OR me.org_name LIKE 'ACINETOBACTER BAUMANNII%')
        GROUP BY me.hadm_id, me.chartdate, me.charttime, me.spec_type_desc
    ) q
    WHERE n_resist_class >= 3
),
mdro_events AS (
    SELECT hadm_id, chartdate, charttime, spec_type_desc FROM mimiciv_hosp.microbiologyevents
      WHERE interpretation='R' AND ab_name='OXACILLIN' AND org_name LIKE 'STAPH AUREUS%'
    UNION ALL
    SELECT hadm_id, chartdate, charttime, spec_type_desc FROM mimiciv_hosp.microbiologyevents
      WHERE interpretation='R' AND ab_name='VANCOMYCIN' AND org_name LIKE 'ENTEROCOCCUS%'
    UNION ALL
    SELECT hadm_id, chartdate, charttime, spec_type_desc FROM mimiciv_hosp.microbiologyevents
      WHERE interpretation='R' AND ab_name IN ('CEFTRIAXONE','CEFTAZIDIME')
        AND (org_name LIKE 'ESCHERICHIA%' OR org_name LIKE 'KLEBSIELLA%' OR org_name LIKE 'ENTEROBACTER%'
             OR org_name LIKE 'CITROBACTER%' OR org_name LIKE 'SERRATIA%' OR org_name LIKE 'PROTEUS%')
    UNION ALL
    SELECT hadm_id, chartdate, charttime, spec_type_desc FROM mimiciv_hosp.microbiologyevents
      WHERE interpretation='R' AND ab_name IN ('MEROPENEM','IMIPENEM','ERTAPENEM')
        AND (org_name LIKE 'ESCHERICHIA%' OR org_name LIKE 'KLEBSIELLA%' OR org_name LIKE 'ENTEROBACTER%'
             OR org_name LIKE 'CITROBACTER%' OR org_name LIKE 'SERRATIA%' OR org_name LIKE 'PROTEUS%')
    UNION ALL
    SELECT hadm_id, chartdate, charttime, spec_type_desc FROM mdr_pa_ab
),
first_mdro AS (
    SELECT hadm_id,
           min(coalesce(charttime, chartdate::timestamp)) AS mdro_time,
           min(CASE WHEN spec_type_desc IN
               ('BLOOD CULTURE','BLOOD','PERITONEAL FLUID','PLEURAL FLUID','ABSCESS','TISSUE')
               THEN coalesce(charttime, chartdate::timestamp) END) AS mdro_sterile_time
    FROM mdro_events
    GROUP BY hadm_id
)
SELECT
    f.stay_id, f.subject_id, f.hadm_id,
    p.anchor_age AS age, p.gender,
    a.admission_type,
    CASE WHEN a.admission_type = 'ELECTIVE' THEN 'elective'
         WHEN a.admission_type IN ('EW EMER.','DIRECT EMER.','URGENT') THEN 'emergency'
         ELSE 'other' END AS adm_category,
    COALESCE(sp.surg_type, 'other') AS surg_type,
    f.intime, f.outtime,
    EXTRACT(EPOCH FROM (f.outtime - f.intime))/86400.0 AS icu_los_days,
    CASE WHEN fm.hadm_id IS NOT NULL AND fm.mdro_time > f.intime + make_interval(hours => :hours) THEN 1 ELSE 0 END AS mdro_flag,
    CASE WHEN fm.mdro_time > f.intime + make_interval(hours => :hours)
         THEN EXTRACT(EPOCH FROM (fm.mdro_time - f.intime))/86400.0 ELSE NULL END AS mdro_days,
    CASE WHEN fm.hadm_id IS NOT NULL AND fm.mdro_sterile_time > f.intime + make_interval(hours => :hours) THEN 1 ELSE 0 END AS mdro_sterile_flag,
    CASE WHEN fm.mdro_sterile_time > f.intime + make_interval(hours => :hours)
         THEN EXTRACT(EPOCH FROM (fm.mdro_sterile_time - f.intime))/86400.0 ELSE NULL END AS mdro_sterile_days
FROM first_icu f
JOIN mimiciv_hosp.admissions a ON f.hadm_id = a.hadm_id
JOIN mimiciv_hosp.patients p ON f.subject_id = p.subject_id
JOIN surg_priority sp ON f.hadm_id = sp.hadm_id AND sp.rn = 1
LEFT JOIN first_mdro fm ON f.hadm_id = fm.hadm_id
WHERE f.rn = 1
  AND p.anchor_age >= 18
  AND f.outtime - f.intime > make_interval(hours => :hours)
  AND (fm.mdro_time IS NULL OR fm.mdro_time > f.intime + make_interval(hours => :hours));

SELECT surg_type, count(*) AS n, sum(mdro_flag) AS mdro_n,
       round(100.0 * sum(mdro_flag) / count(*), 2) AS mdro_rate_pct
FROM mdro_cohort_landmark GROUP BY surg_type ORDER BY n DESC;
