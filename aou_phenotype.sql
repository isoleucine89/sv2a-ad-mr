# !! AoU-CONTROLLED — DO NOT DOWNLOAD TO LOCAL PC !!
-- BigQuery Standard SQL; the result contains participant records.
WITH
ad_concepts AS (
  SELECT 378419 AS concept_id UNION DISTINCT
  SELECT descendant_concept_id FROM `{{CDR}}.concept_ancestor`
  WHERE ancestor_concept_id = 378419
),
dementia_concepts AS (
  SELECT 4182210 AS concept_id UNION DISTINCT
  SELECT descendant_concept_id FROM `{{CDR}}.concept_ancestor`
  WHERE ancestor_concept_id = 4182210
  UNION DISTINCT SELECT concept_id FROM ad_concepts
),
mci_concepts AS (
  SELECT 4297400 AS concept_id
  UNION DISTINCT
  SELECT ca.descendant_concept_id
  FROM `{{CDR}}.concept_ancestor` ca
  JOIN `{{CDR}}.concept` dc ON dc.concept_id = ca.descendant_concept_id
  WHERE ca.ancestor_concept_id = 4297400
    AND dc.standard_concept = 'S' AND dc.domain_id = 'Condition'
    AND dc.invalid_reason IS NULL
),
condition_flags AS (
  SELECT co.person_id, co.condition_start_date AS event_date,
    COALESCE(ad.concept_id IS NOT NULL OR
      (sc.vocabulary_id IN ('ICD10CM', 'ICD10') AND
       REGEXP_CONTAINS(REPLACE(sc.concept_code, '.', ''), r'^G30')) OR
      (sc.vocabulary_id = 'ICD9CM' AND
       REPLACE(sc.concept_code, '.', '') IN ('3310', '33100')), FALSE) AS is_ad,
    COALESCE(de.concept_id IS NOT NULL OR
      (sc.vocabulary_id IN ('ICD10CM', 'ICD10') AND
       REGEXP_CONTAINS(REPLACE(sc.concept_code, '.', ''), r'^(F0[0123]|G30|G310|G3183)')) OR
      (sc.vocabulary_id = 'ICD9CM' AND
       REGEXP_CONTAINS(REPLACE(sc.concept_code, '.', ''), r'^(290|2941|2942|3310|3311|33182)')),
      FALSE) AS is_dementia,
    mc.concept_id IS NOT NULL AS is_mci
  FROM `{{CDR}}.condition_occurrence` co
  LEFT JOIN ad_concepts ad ON co.condition_concept_id = ad.concept_id
  LEFT JOIN dementia_concepts de ON co.condition_concept_id = de.concept_id
  LEFT JOIN mci_concepts mc ON co.condition_concept_id = mc.concept_id
  LEFT JOIN `{{CDR}}.concept` sc ON co.condition_source_concept_id = sc.concept_id
  WHERE co.condition_start_date IS NOT NULL AND co.condition_start_date <= DATE '2025-01-01'
),
ehr_events AS (
  SELECT person_id, event_date, is_ad, (is_dementia OR is_ad) AS is_dementia, is_mci
  FROM condition_flags
  UNION ALL
  SELECT person_id, visit_start_date, FALSE, FALSE, FALSE FROM `{{CDR}}.visit_occurrence`
  WHERE visit_start_date IS NOT NULL AND visit_start_date <= DATE '2025-01-01'
),
dated_events AS (
  SELECT *, MIN(IF(is_ad, event_date, NULL)) OVER (PARTITION BY person_id) AS first_ad_event_date
  FROM ehr_events
),
phenotype AS (
  SELECT person_id, MIN(event_date) AS first_ehr, MAX(event_date) AS last_ehr,
    COUNT(DISTINCT event_date) AS distinct_ehr_dates,
    COUNT(DISTINCT IF(is_ad, event_date, NULL)) AS ad_dates,
    MIN(first_ad_event_date) AS first_ad, MAX(IF(is_ad, event_date, NULL)) AS last_ad,
    COUNTIF(is_dementia) > 0 AS any_dementia,
    COUNT(DISTINCT IF(is_dementia, event_date, NULL)) AS dementia_dates,
    MIN(IF(is_dementia, event_date, NULL)) AS first_dementia,
    MAX(IF(is_dementia, event_date, NULL)) AS last_dementia,
    COUNTIF(is_mci) > 0 AS any_mci,
    COUNT(DISTINCT IF(event_date < first_ad_event_date, event_date, NULL)) AS pre_ad_ehr_dates
  FROM dated_events GROUP BY person_id
),
eligible_ehr AS (
  SELECT p.person_id, EXTRACT(YEAR FROM ph.last_ehr) - {{BIRTH_YEAR}} AS age,
    ph.ad_dates, COALESCE(DATE_DIFF(ph.last_ad, ph.first_ad, DAY), 0) AS ad_span_days,
    DATE_DIFF(ph.last_ehr, ph.first_ehr, DAY) AS ehr_span_days,
    ph.any_dementia, ph.dementia_dates,
    COALESCE(DATE_DIFF(ph.last_dementia, ph.first_dementia, DAY), 0) AS dementia_span_days,
    ph.any_mci,
    COALESCE(ph.first_ad IS NOT NULL AND
      DATE_DIFF(ph.first_ad, ph.first_ehr, DAY) >= 730 AND ph.pre_ad_ehr_dates >= 2 AND
      (ph.first_dementia IS NULL OR ph.first_dementia >= ph.first_ad), FALSE) AS first_ad_washout_ok
  FROM `{{CDR}}.person` p JOIN phenotype ph USING(person_id)
  WHERE ph.distinct_ehr_dates >= 2 AND DATE_DIFF(ph.last_ehr, ph.first_ehr, DAY) >= 365
    AND {{BIRTH_YEAR}} BETWEEN 1800 AND EXTRACT(YEAR FROM ph.last_ehr)
)
SELECT CAST(e.person_id AS STRING) AS s, CAST(e.age AS FLOAT64) AS age,
  birth_sex.sex AS sex, e.ad_dates, e.ad_span_days, e.ehr_span_days,
  e.any_dementia, e.dementia_dates, e.dementia_span_days, e.any_mci, e.first_ad_washout_ok
FROM eligible_ehr e
LEFT JOIN (
  SELECT person_id,
    CASE WHEN COUNT(DISTINCT binary_sex) = 1
               AND COUNTIF(raw_code IS NOT NULL AND binary_sex IS NULL) = 0
         THEN MIN(binary_sex) END AS sex
  FROM (
    SELECT person_id, sex_at_birth_source_concept_id AS raw_code,
      CASE sex_at_birth_source_concept_id WHEN 1585846 THEN 1.0 WHEN 1585847 THEN 0.0 END AS binary_sex
    FROM `{{CDR}}.person`
  )
  GROUP BY person_id
) AS birth_sex ON birth_sex.person_id = e.person_id
WHERE e.age >= 60
