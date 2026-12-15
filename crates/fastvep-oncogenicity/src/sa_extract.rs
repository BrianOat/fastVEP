//! Building an [`OncogenicityInput`] from what the annotation pipeline has
//! already attached to an allele.
//!
//! The record types (`GnomadData`, `RevelData`, `SpliceAiData`) are the germline
//! classifier's, reused rather than copied: they are the deserialised shape of
//! the supplementary-annotation JSON, and a second copy would drift the first
//! time a builder adds a field. What is *not* shared is interpretation. The
//! germline extractor derives PVS1, PM2 and BP7 signals from these records;
//! this one derives nothing germline-shaped, and the somatic criteria read the
//! raw records themselves.

use std::collections::HashMap;

use fastvep_classification::sa_extract::{GnomadData, RevelData, SpliceAiData};
use fastvep_core::{Consequence, GeneAnnotation, SupplementaryAnnotation};
use serde::Deserialize;

use crate::evidence::{GeneRole, GeneRoleEvidence, HotspotEvidence};
use crate::input::{OncogenicityInput, PopulationEvidence};

/// The transcript-level facts the pipeline computes for one allele.
#[derive(Debug, Clone, Copy, Default)]
pub struct AlleleTranscriptView<'a> {
    pub consequences: &'a [Consequence],
    pub gene_symbol: Option<&'a str>,
    pub is_canonical: bool,
    pub amino_acids: Option<&'a (String, String)>,
    pub protein_position: Option<u64>,
    pub hgvs_c: Option<&'a str>,
    pub escapes_nmd: Option<bool>,
}

/// The gene-level side of a row: the annotations of its gene, and which
/// gene-level sources the run loaded.
///
/// A gene-level database is one file for the whole genome, so "loaded" is a
/// run-wide fact here, unlike gnomAD's per-chromosome shards: a gene absent from
/// a loaded hotspot index is a gene with no hotspot.
#[derive(Debug, Clone, Copy, Default)]
pub struct GeneContext<'a> {
    pub annotations: &'a [&'a GeneAnnotation],
    pub cancer_hotspots_loaded: bool,
    pub oncokb_genes_loaded: bool,
}

/// Build the input the oncogenicity criteria read.
///
/// `gnomad_miss_is_absence` says whether a missing gnomAD record for this
/// allele can be trusted to mean the allele is absent from gnomAD: a gnomAD
/// database that holds this chromosome answered the lookup without error, and
/// the lookup used a representation gnomAD stores. Deciding that is the
/// caller's job, because only the caller saw the lookup. See
/// [`PopulationEvidence`].
///
/// The somatic-evidence fields of the result are left `None`; no source for
/// them exists in the pipeline yet.
pub fn extract_oncogenicity_input(
    view: &AlleleTranscriptView<'_>,
    allele_supplementary: &[(String, String)],
    variant_supplementary: &[SupplementaryAnnotation],
    gene: &GeneContext<'_>,
    gnomad_miss_is_absence: bool,
) -> OncogenicityInput {
    let mut gnomad: Option<GnomadData> = None;
    let mut revel: Option<RevelData> = None;
    let mut splice_ai: Option<SpliceAiData> = None;
    let mut phylop: Option<f64> = None;

    // Key spellings follow the germline extractor, which is where each alias
    // was found to be needed.
    for (key, json) in allele_supplementary {
        match key.as_str() {
            "gnomad" => gnomad = serde_json::from_str(json).ok(),
            "revel" => revel = serde_json::from_str(json).ok(),
            "spliceai" | "spliceAi" | "spliceAI" | "splice_ai" => {
                splice_ai = serde_json::from_str(json).ok();
            }
            "phylop" | "phyloP" if phylop.is_none() => phylop = parse_score(json),
            _ => {}
        }
    }
    // PhyloP is positional; depending on the path it arrives per allele or
    // per variant.
    if phylop.is_none() {
        phylop = variant_supplementary
            .iter()
            .find(|sa| matches!(sa.json_key.as_str(), "phylop" | "phyloP"))
            .and_then(|sa| parse_score(&sa.json_string));
    }

    let population = match (gnomad, gnomad_miss_is_absence) {
        (Some(record), _) => PopulationEvidence::Record(record),
        (None, true) => PopulationEvidence::NoRecord,
        (None, false) => PopulationEvidence::Unavailable,
    };

    OncogenicityInput {
        consequences: view.consequences.to_vec(),
        gene_symbol: view.gene_symbol.map(str::to_string),
        is_canonical: view.is_canonical,
        amino_acids: view.amino_acids.cloned(),
        protein_position: view.protein_position,
        hgvs_c: view.hgvs_c.map(str::to_string),
        escapes_nmd: view.escapes_nmd,
        population,
        revel,
        splice_ai,
        phylop,
        gene_role: gene_role_evidence(view, gene),
        hotspot: hotspot_evidence(view, gene),
        established_oncogenic: None,
        functional_domain: None,
        functional: None,
    }
}

/// One gene of the `oncokb_genes` index (`fastvep_sa::sources::oncokb_genes`).
#[derive(Deserialize)]
struct OncokbGene {
    #[serde(rename = "geneType")]
    gene_type: String,
}

/// What OncoKB's cancer gene list says about this row's gene.
///
/// `None` only when no gene-role source is loaded. A gene the list does not
/// include, or includes without a settled role, is `Unknown`: OncoKB has not
/// curated every gene, so absence is not evidence that a gene does not
/// suppress tumors.
fn gene_role_evidence(
    view: &AlleleTranscriptView<'_>,
    gene: &GeneContext<'_>,
) -> Option<GeneRoleEvidence> {
    if !gene.oncokb_genes_loaded {
        return None;
    }
    let unknown = |reason: String| Some(GeneRoleEvidence::Unknown { reason });
    let symbol = view.gene_symbol.unwrap_or("this gene");
    let Some(record) = gene
        .annotations
        .iter()
        .find(|ga| ga.json_key == "oncokb_genes")
    else {
        return unknown(format!(
            "OncoKB's cancer gene list does not include {symbol}"
        ));
    };
    let Ok(parsed) = serde_json::from_str::<OncokbGene>(&record.json_string) else {
        return unknown(format!("the OncoKB record for {symbol} could not be read"));
    };
    let role = |tumor_suppressor, oncogene| {
        Some(GeneRoleEvidence::Curated(GeneRole {
            tumor_suppressor,
            oncogene,
        }))
    };
    match parsed.gene_type.as_str() {
        "TSG" => role(true, false),
        "ONCOGENE" => role(false, true),
        // The SOP's EZH2 example: a gene that is an oncogene in some tumors and a
        // tumor suppressor in others. OncoKB's list is pan-cancer and the run
        // carries no tumor type, so which role applies here cannot be said, and
        // reading both as true would award OVS1 in tumors where the gene acts
        // as an oncogene.
        "ONCOGENE_AND_TSG" => unknown(format!(
            "OncoKB lists {symbol} as both an oncogene and a tumor suppressor, and which applies \
             depends on the tumor type, which this run does not carry"
        )),
        "NEITHER" => role(false, false),
        "INSUFFICIENT_EVIDENCE" => unknown(format!(
            "OncoKB lists {symbol} with insufficient evidence for a role"
        )),
        _ => unknown(format!("OncoKB has not assigned {symbol} a role")),
    }
}

/// One gene of the `cancer_hotspots` index (`fastvep_sa::sources::cancer_hotspots`).
#[derive(Deserialize)]
struct HotspotGene {
    residues: HashMap<String, HotspotResidue>,
}

#[derive(Deserialize)]
struct HotspotResidue {
    #[serde(rename = "ref")]
    reference: String,
    #[serde(rename = "residueSamples")]
    residue_samples: u32,
    changes: HashMap<String, u32>,
}

/// What the hotspot index says about this row's residue.
///
/// `None` only when no hotspot index is loaded. With one loaded, every other
/// outcome is an answer or a stated reason it could not answer.
fn hotspot_evidence(
    view: &AlleleTranscriptView<'_>,
    gene: &GeneContext<'_>,
) -> Option<HotspotEvidence> {
    if !gene.cancer_hotspots_loaded {
        return None;
    }
    let not_indexed = |reason: String| Some(HotspotEvidence::NotIndexed { reason });
    let single = |s: &str| s.len() == 1 && s != "-";
    let (Some((ref_aa, alt_aa)), Some(position)) = (
        view.amino_acids.filter(|(r, a)| single(r) && single(a)),
        view.protein_position,
    ) else {
        return not_indexed(
            "The hotspot index holds single-residue changes; this variant is not one".into(),
        );
    };
    // cancerhotspots numbers residues on one isoform per gene. The reference
    // check below catches most other numberings, but a different isoform can
    // carry the same residue at the same number by chance.
    if !view.is_canonical {
        return not_indexed(
            "Hotspot residues are numbered on one isoform per gene, and this is not the \
             canonical transcript"
                .into(),
        );
    }
    let Some(record) = gene
        .annotations
        .iter()
        .find(|ga| ga.json_key == "cancer_hotspots")
    else {
        return Some(HotspotEvidence::NotHotspot);
    };
    let Ok(parsed) = serde_json::from_str::<HotspotGene>(&record.json_string) else {
        return not_indexed("The hotspot record for this gene could not be read".into());
    };
    let Some(residue) = parsed.residues.get(&position.to_string()) else {
        return Some(HotspotEvidence::NotHotspot);
    };
    if residue.reference != *ref_aa {
        return not_indexed(format!(
            "The hotspot index has {}{position} where this transcript has {ref_aa}{position}: \
             the residues are numbered on different isoforms",
            residue.reference
        ));
    }
    Some(HotspotEvidence::Hotspot {
        residue_samples: residue.residue_samples,
        aa_change_samples: residue.changes.get(alt_aa.as_str()).copied().unwrap_or(0),
        nucleotide_resolved: false,
    })
}

fn parse_score(json: &str) -> Option<f64> {
    json.trim_matches('"').parse().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn view(consequences: &[Consequence]) -> AlleleTranscriptView<'_> {
        AlleleTranscriptView {
            consequences,
            ..Default::default()
        }
    }

    #[test]
    fn reads_the_records_the_germline_classifier_reads() {
        let sa = vec![
            (
                "gnomad".to_string(),
                r#"{"allAf":0.02,"afrAf":0.03}"#.to_string(),
            ),
            ("revel".to_string(), r#"{"score":0.91}"#.to_string()),
            ("spliceAI".to_string(), r#"{"dsAg":0.5}"#.to_string()),
            ("phylop".to_string(), "4.2".to_string()),
        ];
        let input = extract_oncogenicity_input(
            &view(&[Consequence::MissenseVariant]),
            &sa,
            &[],
            &GeneContext::default(),
            true,
        );
        match &input.population {
            PopulationEvidence::Record(g) => assert_eq!(g.afr_af, Some(0.03)),
            other => panic!("expected a gnomAD record, got {other:?}"),
        }
        assert_eq!(input.revel.unwrap().score, Some(0.91));
        assert_eq!(input.splice_ai.unwrap().max_delta_score(), Some(0.5));
        assert_eq!(input.phylop, Some(4.2));
    }

    #[test]
    fn missing_gnomad_record_depends_on_whether_a_miss_can_be_trusted() {
        let v = view(&[Consequence::MissenseVariant]);
        assert!(matches!(
            extract_oncogenicity_input(&v, &[], &[], &GeneContext::default(), true).population,
            PopulationEvidence::NoRecord
        ));
        assert!(matches!(
            extract_oncogenicity_input(&v, &[], &[], &GeneContext::default(), false).population,
            PopulationEvidence::Unavailable
        ));
    }

    #[test]
    fn phylop_falls_back_to_the_variant_level_annotation() {
        let variant_sa = vec![SupplementaryAnnotation {
            json_key: "phyloP".to_string(),
            json_string: "\"1.5\"".to_string(),
            is_array: false,
        }];
        let input = extract_oncogenicity_input(
            &view(&[Consequence::SynonymousVariant]),
            &[],
            &variant_sa,
            &GeneContext::default(),
            false,
        );
        assert_eq!(input.phylop, Some(1.5));
    }

    #[test]
    fn somatic_evidence_is_never_filled_from_germline_sources() {
        // A germline-pathogenic ClinVar record and a LOF-intolerant gene are
        // present; neither may stand in for an established oncogenic variant
        // or a tumor-suppressor role.
        let sa = vec![(
            "clinvar".to_string(),
            r#"{"significance":["Pathogenic"]}"#.to_string(),
        )];
        let input = extract_oncogenicity_input(
            &view(&[Consequence::StopGained]),
            &sa,
            &[],
            &GeneContext::default(),
            true,
        );
        assert!(input.gene_role.is_none());
        assert!(input.established_oncogenic.is_none());
        assert!(input.hotspot.is_none());
        assert!(input.functional_domain.is_none());
        assert!(input.functional.is_none());
    }

    fn hotspot_gene() -> GeneAnnotation {
        GeneAnnotation {
            gene_symbol: "BRAF".into(),
            json_key: "cancer_hotspots".into(),
            json_string:
                r#"{"residues":{"469":{"ref":"G","residueSamples":61,"changes":{"A":34,"E":4}}}}"#
                    .into(),
        }
    }

    /// A canonical missense row of BRAF at `position`, `ref_aa` to `alt_aa`.
    fn hotspot_of(
        position: u64,
        aa: &(String, String),
        canonical: bool,
        annotations: &[&GeneAnnotation],
        loaded: bool,
    ) -> Option<HotspotEvidence> {
        let view = AlleleTranscriptView {
            consequences: &[Consequence::MissenseVariant],
            gene_symbol: Some("BRAF"),
            is_canonical: canonical,
            amino_acids: Some(aa),
            protein_position: Some(position),
            ..Default::default()
        };
        let gene = GeneContext {
            annotations,
            cancer_hotspots_loaded: loaded,
            oncokb_genes_loaded: false,
        };
        extract_oncogenicity_input(&view, &[], &[], &gene, false).hotspot
    }

    fn aa(r: &str, a: &str) -> (String, String) {
        (r.to_string(), a.to_string())
    }

    #[test]
    fn hotspot_residue_gives_both_counts() {
        let g = hotspot_gene();
        assert_eq!(
            hotspot_of(469, &aa("G", "E"), true, &[&g], true),
            Some(HotspotEvidence::Hotspot {
                residue_samples: 61,
                aa_change_samples: 4,
                nucleotide_resolved: false
            })
        );
        // a change the residue has never shown: the residue still counts
        assert!(matches!(
            hotspot_of(469, &aa("G", "W"), true, &[&g], true),
            Some(HotspotEvidence::Hotspot {
                aa_change_samples: 0,
                ..
            })
        ));
    }

    #[test]
    fn without_a_hotspot_index_there_is_no_hotspot_evidence() {
        let g = hotspot_gene();
        assert_eq!(hotspot_of(469, &aa("G", "E"), true, &[&g], false), None);
    }

    #[test]
    fn a_loaded_index_without_the_gene_or_residue_says_not_hotspot() {
        let g = hotspot_gene();
        assert_eq!(
            hotspot_of(470, &aa("G", "E"), true, &[&g], true),
            Some(HotspotEvidence::NotHotspot)
        );
        assert_eq!(
            hotspot_of(469, &aa("G", "E"), true, &[], true),
            Some(HotspotEvidence::NotHotspot)
        );
    }

    #[test]
    fn a_different_reference_residue_is_not_read_as_an_answer() {
        let g = hotspot_gene();
        let r = hotspot_of(469, &aa("S", "E"), true, &[&g], true);
        assert!(
            matches!(&r, Some(HotspotEvidence::NotIndexed { reason }) if reason.contains("isoform")),
            "{r:?}"
        );
    }

    #[test]
    fn a_non_canonical_row_or_a_multi_residue_change_is_not_looked_up() {
        let g = hotspot_gene();
        assert!(matches!(
            hotspot_of(469, &aa("G", "E"), false, &[&g], true),
            Some(HotspotEvidence::NotIndexed { .. })
        ));
        assert!(matches!(
            hotspot_of(469, &aa("GA", "E"), true, &[&g], true),
            Some(HotspotEvidence::NotIndexed { .. })
        ));
    }

    fn role_of(gene_type: Option<&str>, loaded: bool) -> Option<GeneRoleEvidence> {
        let record = gene_type.map(|t| GeneAnnotation {
            gene_symbol: "TP53".into(),
            json_key: "oncokb_genes".into(),
            json_string: format!(r#"{{"geneType":"{t}"}}"#),
        });
        let annotations: Vec<&GeneAnnotation> = record.iter().collect();
        let view = AlleleTranscriptView {
            consequences: &[Consequence::StopGained],
            gene_symbol: Some("TP53"),
            ..Default::default()
        };
        let gene = GeneContext {
            annotations: &annotations,
            oncokb_genes_loaded: loaded,
            ..Default::default()
        };
        extract_oncogenicity_input(&view, &[], &[], &gene, false).gene_role
    }

    #[test]
    fn oncokb_gene_types_map_to_roles() {
        let curated = |tsg, onc| {
            Some(GeneRoleEvidence::Curated(GeneRole {
                tumor_suppressor: tsg,
                oncogene: onc,
            }))
        };
        assert_eq!(role_of(Some("TSG"), true), curated(true, false));
        assert_eq!(role_of(Some("ONCOGENE"), true), curated(false, true));
        assert_eq!(role_of(Some("NEITHER"), true), curated(false, false));
    }

    #[test]
    fn a_gene_with_both_roles_waits_for_a_tumor_type() {
        let r = role_of(Some("ONCOGENE_AND_TSG"), true);
        assert!(
            matches!(&r, Some(GeneRoleEvidence::Unknown { reason }) if reason.contains("tumor type")),
            "{r:?}"
        );
    }

    #[test]
    fn an_unsettled_or_missing_gene_is_unknown_not_negative() {
        for t in [Some("INSUFFICIENT_EVIDENCE"), Some(""), None] {
            assert!(
                matches!(role_of(t, true), Some(GeneRoleEvidence::Unknown { .. })),
                "{t:?}"
            );
        }
    }

    #[test]
    fn without_a_gene_role_source_there_is_no_gene_role() {
        assert_eq!(role_of(Some("TSG"), false), None);
    }
}
