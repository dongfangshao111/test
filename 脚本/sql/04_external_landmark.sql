-- ============================================================
-- Optimized MIMIC-III external cohort, Landmark = :hours
-- Includes MDR-PA / MDR-AB and first-24 h RDW.
-- ============================================================

DROP TABLE IF EXISTS mdro_external_mimiciii_landmark;
CREATE TABLE mdro_external_mimiciii_landmark AS
WITH
surg AS (
    SELECT hadm_id,
        CASE
            WHEN substr(lpad(icd9_code,4,'0'),1,2) BETWEEN '42' AND '54' THEN 'abdominal'
            WHEN substr(lpad(icd9_code,4,'0'),1,2) BETWEEN '35' AND '39' THEN 'cardiac'
            WHEN substr(lpad(icd9_code,4,'0'),1,2) BETWEEN '76' AND '84' THEN 'orthopedic'
            ELSE 'other'
        END AS surg_type
    FROM mimiciii.procedures_icd
    WHERE substr(lpad(icd9_code,4,'0'),1,2) BETWEEN '00' AND '86'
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
        FROM mimiciii.microbiologyevents me
        WHERE me.interpretation = 'R'
          AND (me.org_name LIKE 'PSEUDOMONAS AERUGINOSA%'
               OR me.org_name LIKE 'ACINETOBACTER BAUMANNII%')
        GROUP BY me.hadm_id, me.chartdate, me.charttime, me.spec_type_desc
    ) q
    WHERE n_resist_class >= 3
),
mdro_events AS (
    SELECT hadm_id, chartdate, charttime, spec_type_desc FROM mimiciii.microbiologyevents
      WHERE interpretation='R' AND ab_name='OXACILLIN' AND org_name LIKE 'STAPH AUREUS%'
    UNION ALL
    SELECT hadm_id, chartdate, charttime, spec_type_desc FROM mimiciii.microbiologyevents
      WHERE interpretation='R' AND ab_name='VANCOMYCIN' AND org_name LIKE 'ENTEROCOCCUS%'
    UNION ALL
    SELECT hadm_id, chartdate, charttime, spec_type_desc FROM mimiciii.microbiologyevents
      WHERE interpretation='R' AND ab_name IN ('CEFTRIAXONE','CEFTAZIDIME')
        AND (org_name LIKE 'ESCHERICHIA%' OR org_name LIKE 'KLEBSIELLA%' OR org_name LIKE 'ENTEROBACTER%'
             OR org_name LIKE 'CITROBACTER%' OR org_name LIKE 'SERRATIA%' OR org_name LIKE 'PROTEUS%')
    UNION ALL
    SELECT hadm_id, chartdate, charttime, spec_type_desc FROM mimiciii.microbiologyevents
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
),
abx AS (
    SELECT icustay_id,
        CASE WHEN lower(drug) LIKE '%meropenem%' OR lower(drug) LIKE '%imipenem%'
                  OR lower(drug) LIKE '%ertapenem%' OR lower(drug) LIKE '%doripenem%' THEN 'carbapenem'
             WHEN lower(drug) LIKE '%vancomycin%' THEN 'glycopeptide'
             WHEN lower(drug) LIKE '%piperacillin%' OR lower(drug) LIKE '%ampicillin%sulbactam%'
                  OR lower(drug) LIKE '%amoxicillin%clavulan%' THEN 'penicillin_bl'
             WHEN lower(drug) LIKE '%cefepime%' OR lower(drug) LIKE '%ceftazidime%'
                  OR lower(drug) LIKE '%ceftriaxone%' THEN 'cephalosporin_3_4'
             WHEN lower(drug) LIKE '%cefazolin%' OR lower(drug) LIKE '%cephalexin%' THEN 'cephalosporin_1_2'
             WHEN lower(drug) LIKE '%ciprofloxacin%' OR lower(drug) LIKE '%levofloxacin%' THEN 'fluoroquinolone'
             WHEN lower(drug) LIKE '%gentamicin%' OR lower(drug) LIKE '%tobramycin%'
                  OR lower(drug) LIKE '%amikacin%' THEN 'aminoglycoside'
             WHEN lower(drug) LIKE '%metronidazole%' THEN 'nitroimidazole'
             WHEN lower(drug) LIKE '%linezolid%' THEN 'oxazolidinone'
             WHEN lower(drug) LIKE '%clindamycin%' THEN 'lincosamide'
             WHEN lower(drug) LIKE '%sulfameth%' OR lower(drug) LIKE '%trimethoprim%' THEN 'folate'
             ELSE 'other' END AS abx_class,
        CASE WHEN lower(drug) LIKE '%meropenem%' OR lower(drug) LIKE '%imipenem%'
                  OR lower(drug) LIKE '%vancomycin%' OR lower(drug) LIKE '%piperacillin%'
                  OR lower(drug) LIKE '%cefepime%' OR lower(drug) LIKE '%ceftazidime%'
                  OR lower(drug) LIKE '%linezolid%' OR lower(drug) LIKE '%ertapenem%' THEN 1 ELSE 0 END AS broad,
        startdate, enddate
    FROM mimiciii.prescriptions
),
abx_sum AS (
    SELECT a.icustay_id,
           count(DISTINCT a.abx_class) AS abx_n_class,
           max(a.broad) AS abx_broad,
           max(GREATEST(0, EXTRACT(EPOCH FROM (LEAST(a.enddate, (d.intime + make_interval(hours => :hours))::date) - GREATEST(a.startdate, d.intime::date)))/86400.0)) AS abx_max_days
    FROM abx a
    JOIN mimiciii_derived.icustay_detail d ON a.icustay_id = d.icustay_id
    WHERE a.startdate < (d.intime + make_interval(hours => :hours))::date
      AND a.enddate >= d.intime::date
    GROUP BY a.icustay_id
),
vent_sum AS (
    SELECT v.icustay_id,
           sum(GREATEST(0, EXTRACT(EPOCH FROM (LEAST(v.endtime, d.intime + make_interval(hours => :hours)) - GREATEST(v.starttime, d.intime)))/86400.0)) AS vent_days
    FROM mimiciii_derived.ventilation_durations v
    JOIN mimiciii_derived.icustay_detail d ON v.icustay_id = d.icustay_id
    WHERE v.starttime < d.intime + make_interval(hours => :hours) AND v.endtime > d.intime
    GROUP BY v.icustay_id
),
cvc_sum AS (
    SELECT c.icustay_id,
           sum(GREATEST(0, EXTRACT(EPOCH FROM (LEAST(c.endtime, d.intime + make_interval(hours => :hours)) - GREATEST(c.starttime, d.intime)))/86400.0)) AS cvc_days
    FROM mimiciii_derived.central_line_durations c
    JOIN mimiciii_derived.icustay_detail d ON c.icustay_id = d.icustay_id
    WHERE c.starttime < d.intime + make_interval(hours => :hours) AND c.endtime > d.intime
    GROUP BY c.icustay_id
),
rdw_24 AS (
    SELECT d.hadm_id, max(l.valuenum) AS rdw_max
    FROM (SELECT hadm_id, charttime, valuenum FROM mimiciii.labevents WHERE itemid = 51277 AND valuenum IS NOT NULL) l
    JOIN mimiciii_derived.icustay_detail d ON l.hadm_id = d.hadm_id
    WHERE d.first_icu_stay AND l.charttime BETWEEN d.intime AND d.intime + INTERVAL '24 hours'
    GROUP BY d.hadm_id
)
SELECT
    d.icustay_id, d.subject_id, d.hadm_id,
    d.admission_age AS age, d.gender,
    CASE WHEN a.admission_type = 'ELECTIVE' THEN 'elective'
         WHEN a.admission_type IN ('EMERGENCY','URGENT') THEN 'emergency'
         ELSE 'other' END AS adm_category,
    COALESCE(sp.surg_type, 'other') AS surg_type,
    d.intime, d.outtime, d.los_icu AS icu_los_days,
    ap.apsiii,
    rd.rdw_max,
    COALESCE(vd.vent_days, 0) AS vent_days,
    COALESCE(cd.cvc_days, 0) AS cvc_days,
    COALESCE(ax.abx_n_class, 0) AS abx_n_class,
    COALESCE(ax.abx_broad, 0) AS abx_broad,
    COALESCE(ax.abx_max_days, 0) AS abx_max_days,
    CASE WHEN fm.hadm_id IS NOT NULL AND fm.mdro_time > d.intime + make_interval(hours => :hours) THEN 1 ELSE 0 END AS mdro_flag,
    CASE WHEN fm.mdro_time > d.intime + make_interval(hours => :hours) THEN EXTRACT(EPOCH FROM (fm.mdro_time - d.intime))/86400.0 ELSE NULL END AS mdro_days,
    CASE WHEN fm.hadm_id IS NOT NULL AND fm.mdro_sterile_time > d.intime + make_interval(hours => :hours) THEN 1 ELSE 0 END AS mdro_sterile_flag,
    CASE WHEN fm.mdro_sterile_time > d.intime + make_interval(hours => :hours) THEN EXTRACT(EPOCH FROM (fm.mdro_sterile_time - d.intime))/86400.0 ELSE NULL END AS mdro_sterile_days
FROM mimiciii_derived.icustay_detail d
JOIN mimiciii.admissions a ON d.hadm_id = a.hadm_id
JOIN surg_priority sp ON d.hadm_id = sp.hadm_id AND sp.rn = 1
LEFT JOIN mimiciii_derived.apsiii ap ON d.icustay_id = ap.icustay_id
LEFT JOIN rdw_24 rd ON d.hadm_id = rd.hadm_id
LEFT JOIN vent_sum vd ON d.icustay_id = vd.icustay_id
LEFT JOIN cvc_sum cd ON d.icustay_id = cd.icustay_id
LEFT JOIN abx_sum ax ON d.icustay_id = ax.icustay_id
LEFT JOIN first_mdro fm ON d.hadm_id = fm.hadm_id
WHERE d.first_icu_stay
  AND d.admission_age >= 18
  AND d.outtime - d.intime > make_interval(hours => :hours)
  AND (fm.mdro_time IS NULL OR fm.mdro_time > d.intime + make_interval(hours => :hours));

SELECT surg_type, count(*) AS n, sum(mdro_flag) AS mdro_n,
       round(100.0*sum(mdro_flag)/count(*),2) AS mdro_rate_pct
FROM mdro_external_mimiciii_landmark GROUP BY surg_type ORDER BY n DESC;
