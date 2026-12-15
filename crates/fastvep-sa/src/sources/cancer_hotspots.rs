//! cancerhotspots.org single-residue hotspots, as a gene-level `.oga` index.
//!
//! The somatic SOP (Horak 2022, Table 2) names cancerhotspots.org for OS3, OM3
//! and OP3 and splits them on two counts: samples with a variant at the residue,
//! and samples with this amino-acid change. The v2 release
//! (`hotspots_v2.xls`, sheet `SNV-hotspots`) gives both, one row per
//! (gene, residue, variant amino acid):
//!
//! - `Reference_Amino_Acid` is `G:61`: the reference residue and the count at
//!   the residue (it equals `Mutation_Count` on every row of v2);
//! - `Variant_Amino_Acid` is `E:4`: this change and its count. BRAF p.G469 has
//!   `E:4`, the count Horak's BRAF p.Gly469Glu example uses.
//!
//! `Total_Samples` is the size of the whole cohort (24,592 in v2), not a count
//! at the residue, and is not read.
//!
//! The input is that sheet exported as TSV (the workbook is `.xls`, and a
//! conversion step is cheaper than a spreadsheet reader in the build). Columns
//! are found by name. Rows whose position is not a residue number - v2 has 86
//! splice-site rows such as `X187_splice` - are skipped: they are not residue
//! hotspots, and indexing them under a residue would be wrong.
//!
//! Each gene's JSON is
//! `{"residues":{"469":{"ref":"G","residueSamples":61,"changes":{"E":4,...}}}}`.

use crate::common::GeneRecord;
use anyhow::{bail, Context, Result};
use std::collections::BTreeMap;
use std::io::BufRead;

#[derive(Default)]
struct Residue {
    reference: String,
    residue_samples: u32,
    changes: BTreeMap<String, u32>,
}

/// `G:61` → (`G`, 61).
fn split_count(cell: &str, column: &str, line: usize) -> Result<(String, u32)> {
    let (aa, count) = cell
        .trim()
        .split_once(':')
        .with_context(|| format!("line {line}: {column} {cell:?} is not AA:count"))?;
    let count = count
        .parse()
        .with_context(|| format!("line {line}: {column} {cell:?} has no count"))?;
    Ok((aa.to_string(), count))
}

pub fn parse_cancer_hotspots<R: BufRead>(reader: R) -> Result<Vec<GeneRecord>> {
    let mut lines = reader.lines().enumerate();
    let (_, header) = lines.next().context("empty cancer hotspots file")?;
    let header = header.context("reading cancer hotspots header")?;
    let names: Vec<&str> = header.split('\t').map(str::trim).collect();
    let column = |name: &str| {
        names
            .iter()
            .position(|n| *n == name)
            .with_context(|| format!("cancer hotspots TSV has no {name} column"))
    };
    let (gene_col, pos_col, ref_col, alt_col) = (
        column("Hugo_Symbol")?,
        column("Amino_Acid_Position")?,
        column("Reference_Amino_Acid")?,
        column("Variant_Amino_Acid")?,
    );

    let mut genes: BTreeMap<String, BTreeMap<u32, Residue>> = BTreeMap::new();
    for (i, line) in lines {
        let line = line.context("reading cancer hotspots")?;
        let number = i + 1;
        if line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let cell = |c: usize| fields.get(c).map(|s| s.trim()).unwrap_or("");
        let gene = cell(gene_col);
        let Ok(position) = cell(pos_col).parse::<u32>() else {
            continue;
        };
        if gene.is_empty() {
            bail!("line {number}: no Hugo_Symbol");
        }
        let (reference, residue_samples) =
            split_count(cell(ref_col), "Reference_Amino_Acid", number)?;
        let (alt, change_samples) = split_count(cell(alt_col), "Variant_Amino_Acid", number)?;

        let residue = genes
            .entry(gene.to_string())
            .or_default()
            .entry(position)
            .or_default();
        if residue.reference.is_empty() {
            residue.reference = reference;
            residue.residue_samples = residue_samples;
        } else if residue.reference != reference || residue.residue_samples != residue_samples {
            // Every row of a residue repeats its reference and count; rows that
            // disagree are not one residue, and neither can be trusted.
            bail!("line {number}: {gene} {position} disagrees with an earlier row of the residue");
        }
        if residue
            .changes
            .insert(alt.clone(), change_samples)
            .is_some()
        {
            bail!("line {number}: {gene} {position} lists {alt} twice");
        }
    }

    Ok(genes
        .into_iter()
        .map(|(gene, residues)| {
            let residues: serde_json::Map<String, serde_json::Value> = residues
                .into_iter()
                .map(|(position, r)| {
                    (
                        position.to_string(),
                        serde_json::json!({
                            "ref": r.reference,
                            "residueSamples": r.residue_samples,
                            "changes": r.changes,
                        }),
                    )
                })
                .collect();
            GeneRecord {
                gene_symbol: gene,
                json: serde_json::json!({ "residues": residues }).to_string(),
            }
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "Hugo_Symbol\tAmino_Acid_Position\tlog10_pvalue\tMutation_Count\tReference_Amino_Acid\tTotal_Samples\tVariant_Amino_Acid";

    fn parse(rows: &[&str]) -> Result<Vec<GeneRecord>> {
        let text = std::iter::once(HEADER)
            .chain(rows.iter().copied())
            .collect::<Vec<_>>()
            .join("\n");
        parse_cancer_hotspots(text.as_bytes())
    }

    #[test]
    fn rows_of_a_residue_become_one_residue_with_every_change() {
        let records = parse(&[
            "BRAF\t469\t-80\t61\tG:61\t24592\tA:34",
            "BRAF\t469\t-80\t61\tG:61\t24592\tE:4",
            "BRAF\t600\t-300\t897\tV:897\t24592\tE:833",
            "KRAS\t12\t-300\t2175\tG:2175\t24592\tD:757",
        ])
        .unwrap();
        assert_eq!(records.len(), 2);
        let braf: serde_json::Value = serde_json::from_str(&records[0].json).unwrap();
        assert_eq!(records[0].gene_symbol, "BRAF");
        assert_eq!(braf["residues"]["469"]["ref"], "G");
        assert_eq!(braf["residues"]["469"]["residueSamples"], 61);
        assert_eq!(braf["residues"]["469"]["changes"]["E"], 4);
        assert_eq!(braf["residues"]["469"]["changes"]["A"], 34);
        assert_eq!(braf["residues"]["600"]["changes"]["E"], 833);
    }

    #[test]
    fn splice_rows_are_not_residues() {
        let records = parse(&[
            "TP53\tX187_splice\t-10\t12\tsplice:12\t24592\tsplice:12",
            "TP53\t175\t-300\t416\tR:416\t24592\tH:386",
        ])
        .unwrap();
        let tp53: serde_json::Value = serde_json::from_str(&records[0].json).unwrap();
        assert_eq!(tp53["residues"].as_object().unwrap().len(), 1);
        assert!(tp53["residues"]["175"].is_object());
    }

    #[test]
    fn rows_of_one_residue_that_disagree_are_refused() {
        let err = parse(&[
            "BRAF\t469\t-80\t61\tG:61\t24592\tA:34",
            "BRAF\t469\t-80\t60\tG:60\t24592\tE:4",
        ]);
        assert!(err.is_err());
    }

    #[test]
    fn a_missing_column_is_named() {
        let err = parse_cancer_hotspots(&b"Hugo_Symbol\tAmino_Acid_Position\n"[..])
            .unwrap_err()
            .to_string();
        assert!(err.contains("Reference_Amino_Acid"), "{err}");
    }
}
