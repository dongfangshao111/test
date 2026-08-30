-- ============================================================
-- Optimized sterile-site outcome for MIMIC-IV Landmark = :hours
-- ============================================================

DROP TABLE IF EXISTS mdro_sterile_landmark;
CREATE TABLE mdro_sterile_landmark AS
SELECT mc.stay_id, mc.hadm_id,
       mc.mdro_sterile_flag,
       mc.mdro_sterile_days
FROM mdro_cohort_landmark mc;

SELECT surg_type, count(*) AS n, sum(s.mdro_sterile_flag) AS sterile_mdro_n,
       round(100.0 * sum(s.mdro_sterile_flag) / count(*), 2) AS sterile_rate_pct
FROM mdro_sterile_landmark s JOIN mdro_cohort_landmark mc ON s.stay_id = mc.stay_id
GROUP BY mc.surg_type ORDER BY n DESC;
