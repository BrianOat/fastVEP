//! End-to-end check that `--somatic` reaches the output, and that it reads
//! gnomAD the way OP4 needs.
//!
//! OP4 ("absent from controls") turns a *missing* gnomAD record into evidence,
//! so the one thing this pipeline must not do is treat a lookup that could not
//! have succeeded as a lookup that found nothing. Without a FASTA the SA loop
//! queries an indel in its raw VCF spelling, which can miss the left-aligned
//! record gnomAD stores; such a miss has to stay "not evaluable". A
//! substitution has one spelling and is safe either way. Nor may a miss count
//! when no loaded gnomAD database holds the variant's chromosome at all.
//!
//! It also pins down that `--somatic` is additive: the germline ACMG output
//! must not change when it is turned on.

use fastvep_cli::pipeline::sa_build::run_sa_build;
use fastvep_cli::pipeline::{run_annotate, AnnotateConfig, PickFlags};
use serde_json::Value;
use std::fs;
use std::path::Path;

// Single-exon coding transcript on contig `1`: ATG TGG CGG TAA (Met Trp Arg Ter).
const GFF3: &str = "##gff-version 3\n\
1\ttest\tgene\t1\t12\t.\t+\t.\tID=gene:ENSG_ONC1;Name=ONCTEST;gene_name=ONCTEST;biotype=protein_coding\n\
1\ttest\tmRNA\t1\t12\t.\t+\t.\tID=transcript:ENST_ONC1;Parent=gene:ENSG_ONC1;biotype=protein_coding\n\
1\ttest\texon\t1\t12\t.\t+\t.\tID=exon:ENSE_ONC1;Parent=transcript:ENST_ONC1;rank=1\n\
1\ttest\tCDS\t1\t12\t.\t+\t0\tID=CDS:ENSP_ONC1;Parent=transcript:ENST_ONC1\n";

const FASTA: &str = ">1\nATGTGGCGGTAA\n";

// `common`: Trp2Ser, in gnomAD at 2% in NFE, so SBS1.
// `absent_snv`: Arg3Gln, not in gnomAD, so OP4.
// `absent_indel`: in-frame insertion, not in gnomAD; OP4 only with a FASTA.
const VCF: &str = "##fileformat=VCFv4.2\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
1\t5\tcommon\tG\tC\t.\tPASS\t.\n\
1\t6\tabsent_indel\tG\tGCGG\t.\tPASS\t.\n\
1\t8\tabsent_snv\tG\tA\t.\tPASS\t.\n";

const GNOMAD: &str = "##fileformat=VCFv4.2\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
1\t5\t.\tG\tC\t.\tPASS\tAF=0.02;AC=2000;AN=100000;nhomalt=10;AF_nfe=0.02;AF_afr=0.001\n";

fn config(dir: &Path, output: &Path, format: &str, fasta: bool, somatic: bool) -> AnnotateConfig {
    AnnotateConfig {
        input: dir.join("in.vcf").to_string_lossy().into(),
        output: output.to_string_lossy().into(),
        gff3: vec![dir.join("test.gff3").to_string_lossy().into()],
        fasta: fasta.then(|| dir.join("test.fa").to_string_lossy().into()),
        output_format: format.into(),
        pick: PickFlags::default(),
        hgvs: false,
        columns: Default::default(),
        compat: Default::default(),
        exclude: Default::default(),
        distance: 0,
        cache_dir: None,
        transcript_cache: None,
        sa_dir: Some(dir.join("sa").to_string_lossy().into()),
        sa_only: false,
        acmg: false,
        acmg_config: None,
        pick_order: None,
        functional_evidence: None,
        proband: None,
        mother: None,
        father: None,
        gene_list: None,
        explicit_alleles: false,
        qc_rules: None,
        show_progress: false,
        somatic,
    }
}

fn setup() -> tempfile::TempDir {
    setup_with_gnomad(GNOMAD)
}

/// The fixture with a gnomAD database built from `gnomad_vcf`.
fn setup_with_gnomad(gnomad_vcf: &str) -> tempfile::TempDir {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("test.gff3"), GFF3).unwrap();
    fs::write(dir.join("test.fa"), FASTA).unwrap();
    fs::write(dir.join("in.vcf"), VCF).unwrap();
    fs::write(dir.join("gnomad.vcf"), gnomad_vcf).unwrap();
    fs::create_dir(dir.join("sa")).unwrap();
    run_sa_build(
        "gnomad",
        dir.join("gnomad.vcf").to_str().unwrap(),
        dir.join("sa").join("gnomad").to_str().unwrap(),
        "GRCh38",
        None,
        &[],
        false,
    )
    .unwrap();
    tmp
}

/// The `oncogenicity` object of the one transcript consequence of variant `id`.
fn oncogenicity<'a>(variants: &'a [Value], id: &str) -> &'a Value {
    let v = variants
        .iter()
        .find(|v| v["id"] == id)
        .unwrap_or_else(|| panic!("no variant {id}"));
    &v["transcript_consequences"][0]["oncogenicity"]
}

fn outcome<'a>(onc: &'a Value, code: &str) -> &'a str {
    onc["criteria"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["code"] == code)
        .unwrap_or_else(|| panic!("no {code} in {onc}"))["outcome"]
        .as_str()
        .unwrap()
}

fn annotate_json(fasta: bool, somatic: bool) -> Vec<Value> {
    let tmp = setup();
    let out = tmp.path().join("out.json");
    run_annotate(config(tmp.path(), &out, "json", fasta, somatic)).unwrap();
    serde_json::from_str(&fs::read_to_string(&out).unwrap()).unwrap()
}

/// Annotate the fixture with `--acmg`, with or without `--somatic`, and return
/// the raw output.
fn annotate_acmg(format: &str, somatic: bool) -> String {
    let tmp = setup();
    let out = tmp.path().join(format!("out.{format}"));
    let mut cfg = config(tmp.path(), &out, format, true, somatic);
    cfg.acmg = true;
    run_annotate(cfg).unwrap();
    fs::read_to_string(&out).unwrap()
}

#[test]
fn somatic_result_reaches_json_with_every_criterion() {
    let variants = annotate_json(true, true);
    let onc = oncogenicity(&variants, "absent_snv");
    assert_eq!(onc["criteria"].as_array().unwrap().len(), 17);
    // Premise: gnomAD was loaded and consulted, so the absent SNV is absent.
    assert_eq!(outcome(onc, "OP4"), "met");
    // No cancer hotspot source exists: unknown, not negative.
    assert_eq!(outcome(onc, "OS3"), "not_evaluable");
    assert_eq!(onc["points"], 1);
    assert_eq!(onc["shorthand"], "VUS");
}

#[test]
fn common_variant_gets_benign_frequency_evidence() {
    let variants = annotate_json(true, true);
    let onc = oncogenicity(&variants, "common");
    assert_eq!(outcome(onc, "SBS1"), "met");
    assert_eq!(outcome(onc, "SBVS1"), "not_met");
    assert_eq!(outcome(onc, "OP4"), "not_met");
    assert_eq!(onc["shorthand"], "LB");
}

#[test]
fn unnormalised_indel_miss_is_not_absence() {
    let without_fasta = annotate_json(false, true);
    assert_eq!(
        outcome(oncogenicity(&without_fasta, "absent_indel"), "OP4"),
        "not_evaluable"
    );
    // A substitution needs no normalising, so it is still absent without one.
    assert_eq!(
        outcome(oncogenicity(&without_fasta, "absent_snv"), "OP4"),
        "met"
    );

    let with_fasta = annotate_json(true, true);
    assert_eq!(
        outcome(oncogenicity(&with_fasta, "absent_indel"), "OP4"),
        "met"
    );
}

#[test]
fn without_flag_nothing_is_classified() {
    let variants = annotate_json(true, false);
    assert!(variants.iter().all(|v| v["transcript_consequences"][0]
        .get("oncogenicity")
        .is_none()));
}

#[test]
fn somatic_result_reaches_vcf_csq() {
    let tmp = setup();
    let out = tmp.path().join("out.vcf");
    run_annotate(config(tmp.path(), &out, "vcf", true, true)).unwrap();
    let vcf = fs::read_to_string(&out).unwrap();
    assert!(vcf.contains("|ONCOGENICITY|ONCOGENICITY_CRITERIA"));
    let line = vcf.lines().find(|l| l.contains("\tabsent_snv\t")).unwrap();
    assert!(line.contains("|VUS|OP4"), "{line}");
}

#[test]
fn miss_on_a_chromosome_no_gnomad_database_holds_is_not_absence() {
    // gnomAD databases are built one per chromosome, and a database asked
    // about a chromosome it does not hold answers "no record". Here the only
    // gnomAD database holds contig 2 and every variant is on contig 1, so no
    // lookup could have found anything - OP4 must not read that as absence.
    let gnomad_chr2_only = "##fileformat=VCFv4.2\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
2\t100\t.\tA\tG\t.\tPASS\tAF=0.001;AC=100;AN=100000;nhomalt=0;AF_nfe=0.001\n";
    let tmp = setup_with_gnomad(gnomad_chr2_only);
    let out = tmp.path().join("out.json");
    run_annotate(config(tmp.path(), &out, "json", true, true)).unwrap();
    let variants: Vec<Value> = serde_json::from_str(&fs::read_to_string(&out).unwrap()).unwrap();
    for id in ["absent_snv", "absent_indel", "common"] {
        let onc = oncogenicity(&variants, id);
        assert_eq!(outcome(onc, "OP4"), "not_evaluable", "{id}");
        assert_eq!(outcome(onc, "SBS1"), "not_evaluable", "{id}");
    }
}

/// Remove every `oncogenicity` key, wherever it sits.
fn strip_oncogenicity(v: &mut Value) {
    match v {
        Value::Object(map) => {
            map.remove("oncogenicity");
            map.values_mut().for_each(strip_oncogenicity);
        }
        Value::Array(items) => items.iter_mut().for_each(strip_oncogenicity),
        _ => {}
    }
}

#[test]
fn somatic_leaves_acmg_json_output_unchanged() {
    let mut without: Value = serde_json::from_str(&annotate_acmg("json", false)).unwrap();
    let mut with: Value = serde_json::from_str(&annotate_acmg("json", true)).unwrap();

    // Premise: ACMG ran and produced evidence, so equality is not vacuous.
    let acmg_met = without
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|v| v["transcript_consequences"].as_array().unwrap())
        .flat_map(|tc| tc["acmg"]["criteria"].as_array().unwrap())
        .filter(|c| c["met"] == true)
        .count();
    assert!(acmg_met > 0, "fixture produced no met ACMG criteria");
    // And --somatic did add its own field.
    assert!(with[0]["transcript_consequences"][0]
        .get("oncogenicity")
        .is_some());

    strip_oncogenicity(&mut without);
    strip_oncogenicity(&mut with);
    assert_eq!(
        without, with,
        "--somatic changed output other than its own field"
    );
}

#[test]
fn somatic_leaves_acmg_vcf_output_unchanged() {
    let without = annotate_acmg("vcf", false);
    let with = annotate_acmg("vcf", true);
    const OWN: [&str; 2] = ["ONCOGENICITY", "ONCOGENICITY_CRITERIA"];

    let names = |vcf: &str| -> Vec<String> {
        vcf.lines()
            .find(|l| l.starts_with("##INFO=<ID=CSQ"))
            .unwrap()
            .split("Format: ")
            .nth(1)
            .unwrap()
            .trim_end_matches("\">")
            .split('|')
            .map(str::to_string)
            .collect()
    };
    // The columns are --somatic's own: absent without it, and appended after
    // every column a run without it writes, so none of those moves.
    let (names_without, names_with) = (names(&without), names(&with));
    assert!(!names_without.iter().any(|n| OWN.contains(&n.as_str())));
    assert_eq!(names_with[..names_without.len()], names_without[..]);
    assert_eq!(names_with[names_without.len()..], OWN);
    let acmg = names_without.iter().position(|x| x == "ACMG").unwrap();

    // Every CSQ column but the two --somatic owns, per variant line.
    let rows = |vcf: &str, keep: usize| -> Vec<Vec<Vec<String>>> {
        vcf.lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let info = l.split('\t').nth(7).unwrap();
                let csq = info
                    .split(';')
                    .find_map(|kv| kv.strip_prefix("CSQ="))
                    .unwrap();
                csq.split(',')
                    .map(|entry| entry.split('|').take(keep).map(str::to_string).collect())
                    .collect()
            })
            .collect()
    };
    let (a, b) = (
        rows(&without, names_without.len()),
        rows(&with, names_without.len()),
    );
    assert!(
        a.iter().flatten().any(|entry| !entry[acmg].is_empty()),
        "fixture produced no ACMG classification"
    );
    assert_eq!(a, b, "--somatic changed a CSQ column other than its own");
    // The non-CSQ part of the header and records must match too.
    let non_csq = |vcf: &str| -> Vec<String> {
        vcf.lines()
            .filter(|l| !l.starts_with("##INFO=<ID=CSQ"))
            .map(|l| l.split("CSQ=").next().unwrap().to_string())
            .collect()
    };
    assert_eq!(non_csq(&without), non_csq(&with));
}

/// cancerhotspots.org rows (`fastvep_sa::sources::cancer_hotspots`): residue 3
/// of ONCTEST is a hotspot with 60 samples, 12 of them Arg>Gln.
const HOTSPOTS: &str =
    "Hugo_Symbol\tAmino_Acid_Position\tMutation_Count\tReference_Amino_Acid\tVariant_Amino_Acid\n\
ONCTEST\t3\t60\tR:60\tQ:12\n\
ONCTEST\t3\t60\tR:60\tW:48\n";

#[test]
fn hotspot_index_answers_os3_om3_op3() {
    let tmp = setup();
    let dir = tmp.path();
    // Hotspot residues are looked up on the canonical transcript only, so the
    // fixture's one transcript is tagged as Ensembl tags it.
    let canonical = GFF3.replace(
        "biotype=protein_coding\n1\ttest\texon",
        "biotype=protein_coding;tag=Ensembl_canonical\n1\ttest\texon",
    );
    assert_ne!(canonical, GFF3);
    fs::write(dir.join("test.gff3"), canonical).unwrap();
    fs::write(dir.join("hotspots.tsv"), HOTSPOTS).unwrap();
    run_sa_build(
        "cancer_hotspots",
        dir.join("hotspots.tsv").to_str().unwrap(),
        dir.join("sa").join("cancer_hotspots").to_str().unwrap(),
        "GRCh38",
        None,
        &[],
        false,
    )
    .unwrap();
    let out = dir.join("out.json");
    run_annotate(config(dir, &out, "json", true, true)).unwrap();
    let variants: Vec<Value> = serde_json::from_str(&fs::read_to_string(&out).unwrap()).unwrap();

    // Arg3Gln: 60 samples at the residue, 12 with this change - OS3 (Table 2: >= 50 and >= 10).
    let hot = oncogenicity(&variants, "absent_snv");
    assert_eq!(outcome(hot, "OS3"), "met", "{hot}");
    assert_eq!(outcome(hot, "OM3"), "not_met");
    assert_eq!(outcome(hot, "OP3"), "not_met");
    // Trp2Ser: the gene is indexed and residue 2 is not a hotspot.
    let cold = oncogenicity(&variants, "common");
    for code in ["OS3", "OM3", "OP3"] {
        assert_eq!(outcome(cold, code), "not_met", "{code}: {cold}");
    }
    // An in-frame insertion is not a single-residue change: not looked up.
    let indel = oncogenicity(&variants, "absent_indel");
    assert_eq!(outcome(indel, "OS3"), "not_evaluable");
}

#[test]
fn without_a_hotspot_index_hotspot_criteria_are_not_evaluable() {
    let variants = annotate_json(true, true);
    let onc = oncogenicity(&variants, "absent_snv");
    for code in ["OS3", "OM3", "OP3"] {
        assert_eq!(outcome(onc, code), "not_evaluable", "{code}: {onc}");
    }
}

/// Annotate a start-lost of ONCTEST (ATG > ATA, a null variant) with an
/// OncoKB cancer gene list built from `oncokb_tsv`, and return its OVS1.
fn ovs1_with_oncokb(oncokb_tsv: Option<&str>) -> (String, String) {
    let tmp = setup();
    let dir = tmp.path();
    fs::write(
        dir.join("in.vcf"),
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         1\t3\tstart_lost\tG\tA\t.\tPASS\t.\n",
    )
    .unwrap();
    if let Some(tsv) = oncokb_tsv {
        fs::write(dir.join("oncokb.tsv"), tsv).unwrap();
        run_sa_build(
            "oncokb_genes",
            dir.join("oncokb.tsv").to_str().unwrap(),
            dir.join("sa").join("oncokb_genes").to_str().unwrap(),
            "GRCh38",
            None,
            &[],
            false,
        )
        .unwrap();
    }
    let out = dir.join("out.json");
    run_annotate(config(dir, &out, "json", true, true)).unwrap();
    let variants: Vec<Value> = serde_json::from_str(&fs::read_to_string(&out).unwrap()).unwrap();
    let onc = oncogenicity(&variants, "start_lost");
    let ovs1 = onc["criteria"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["code"] == "OVS1")
        .unwrap();
    (
        ovs1["outcome"].as_str().unwrap().to_string(),
        ovs1["summary"].as_str().unwrap().to_string(),
    )
}

const ONCOKB_HEADER: &str = "Hugo Symbol\tEntrez Gene ID\tGene Type\tOncoKB Annotated\n";

#[test]
fn oncokb_gene_role_answers_ovs1() {
    let tsg = format!("{ONCOKB_HEADER}ONCTEST\t1\tTSG\tYes\n");
    assert_eq!(ovs1_with_oncokb(Some(&tsg)).0, "met");

    let oncogene = format!("{ONCOKB_HEADER}ONCTEST\t1\tONCOGENE\tYes\n");
    assert_eq!(ovs1_with_oncokb(Some(&oncogene)).0, "not_met");
}

#[test]
fn a_gene_oncokb_has_not_curated_leaves_ovs1_not_evaluable() {
    // A gene missing from the list is not thereby known not to suppress tumors.
    let other = format!("{ONCOKB_HEADER}TP53\t7157\tTSG\tYes\n");
    let (outcome, summary) = ovs1_with_oncokb(Some(&other));
    assert_eq!(outcome, "not_evaluable");
    assert!(summary.contains("does not include ONCTEST"), "{summary}");

    let unsettled = format!("{ONCOKB_HEADER}ONCTEST\t1\tINSUFFICIENT_EVIDENCE\tYes\n");
    assert_eq!(ovs1_with_oncokb(Some(&unsettled)).0, "not_evaluable");

    assert_eq!(ovs1_with_oncokb(None).0, "not_evaluable");
}
