# 11_hpa_ihc — Human Protein Atlas immunohistochemistry reference

Descriptive protein-level reference for the three candidate genes (*PRMT2*, *CMTM8*, *SERPINB6*),
added in revision (Methods 2.11 and Discussion; Tables S14 and S15). No HPA image is reproduced
in the manuscript or supplement: HPA images are licensed CC BY-SA 4.0, which is not compatible
with MDPI's CC BY 4.0.

**This is not independent validation.** HPA sections are not linked to germline genotype, HPA
annotates tumour cells rather than T-cell subsets, and only two to three adenocarcinoma
specimens were stained per antibody. The annotations are reported as a protein-level reference
and are treated as descriptive throughout the manuscript.

## Source

Human Protein Atlas (HPA), version 26 (entry `version="26"` in the XML files), accessed on
27 December 2026:

| Gene | Ensembl | UniProt | HPA XML | Antibodies with cervical cancer IHC |
|---|---|---|---|---|
| PRMT2 | ENSG00000160310 | P55345 | https://www.proteinatlas.org/ENSG00000160310.xml | HPA018976 (AB_1855719), HPA029591 (AB_10601250) |
| CMTM8 | ENSG00000170293 | Q8IZV2 | https://www.proteinatlas.org/ENSG00000170293.xml | HPA055077 (AB_2682691) |
| SERPINB6 | ENSG00000124570 | P35237 | https://www.proteinatlas.org/ENSG00000124570.xml | HPA009668 (AB_1079919), HPA012736 (AB_1856729) |

The raw XML files are kept in `raw/`. The second CMTM8 antibody HPA073258 had no cervical
cancer immunohistochemistry record in HPA version 26 and is not summarised.

HPA gene-level immunohistochemical reliability grades: PRMT2 **uncertain** ("Pending external
verification. Caution, Splice and/or transcript discrepancy exists."); CMTM8 **approved**
("Medium consistency between antibody staining and RNA expression data. Pending external
verification."); SERPINB6 **enhanced** ("Medium consistency between antibody staining and RNA
expression data.").

## Files

| File | Content |
|---|---|
| `extract_hpa_ihc.py` | Parses `raw/*.xml` and writes the three CSV tables and `hpa_parsed.json` |
| `hpa_cervical_cancer_patient_level.csv` | 58 patient-by-antibody records from 29 unique cervical cancer patients (5 antibodies) |
| `hpa_normal_cervix.csv` | 24 patient-by-cell-type-by-antibody records from normal cervix (glandular cells and squamous epithelial cells) |
| `hpa_summary_by_antibody.csv` | 5 antibody-level summary rows (normal cervix staining; counts of high / medium / low / not detected; squamous cell carcinoma, NOS and adenocarcinoma, NOS counts; adenocarcinoma patients with staining grade) |
| `hpa_parsed.json` | Intermediate parsed XML content |

Columns of the patient-level tables follow HPA annotations: `Staining` (High, Medium, Low or
Not detected), `Intensity` (Strong, Moderate, Weak or Negative), `Quantity` (<25%, 25–75%,
>75% or none) and `Location`. Cancer sections report tumour-cell staining; normal cervix
records report glandular and squamous epithelial cells separately.

## Key numbers (HPA version 26)

- **PRMT2**: HPA018976 scored 12/12 tumours as not detected (including all three
  adenocarcinomas); HPA029591 scored 1/12 tumours as medium (moderate; patient 2480,
  adenocarcinoma) and 11/12 as not detected. Normal cervix: not detected with HPA018976
  (2 patients); low (moderate, <25%) with HPA029591 (3 patients). The two antibodies differ
  for patient 2480 (HPA018976 not detected, weak; HPA029591 medium, moderate).
- **CMTM8**: HPA055077 scored 1/11 tumours as low (weak; patient 1733, adenocarcinoma), 10/11
  as not detected, and 0/11 at medium or high. Normal cervix: low (weak, 25–75%) in 3
  patients.
- **SERPINB6**: HPA009668 scored 2 high, 7 medium, 2 low and 1 not detected among 12 tumours
  (adenocarcinomas: two high, one medium); HPA012736 scored 4 high and 7 medium among 11
  tumours (all three adenocarcinomas high). Normal cervix: glandular cells medium (moderate,
  >75%) with HPA009668 (squamous cells not detected, weak, <25%); squamous cells medium
  (moderate, >75%) with HPA012736 (glandular cells not recorded).
- **Unique adenocarcinoma patients** across antibodies: 1733, 1881, 2480, 2528, 2986 (mixed
  adenocarcinoma + squamous cell carcinoma specimen), 3349 (six patients).

## Run

```
python extract_hpa_ihc.py
```

Requires `lxml`. The script writes the CSV tables and `hpa_parsed.json` into this folder.

## Licence and attribution

Data from the Human Protein Atlas (https://www.proteinatlas.org), version 26,
are licensed under CC BY-SA 4.0. The manuscript cites the HPA tissue map (Uhlén et al., Science
2015, 347, 1260419) and the HPA database (version 26). No HPA images are redistributed here or
in the manuscript/supplement.