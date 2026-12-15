//! OncoKB's cancer gene list, as a gene-level `.oga` index of gene role.
//!
//! The somatic SOP (Horak 2022) asks for a "bona fide" tumor suppressor (OVS1)
//! and a "known" oncogene or tumor suppressor (OM2): a curated role. OncoKB's
//! `cancerGeneList.txt` (`https://www.oncokb.org/api/v1/utils/cancerGeneList.txt`)
//! gives one per gene in its `Gene Type` column. In the list read on 2026-12-15
//! the values were `ONCOGENE`, `TSG`, `ONCOGENE_AND_TSG`, `NEITHER`,
//! `INSUFFICIENT_EVIDENCE`, and blank for the genes the list carries from other
//! resources that OncoKB has not annotated (`OncoKB Annotated: No`).
//!
//! Each gene's JSON is `{"geneType":"TSG"}`, the value as OncoKB writes it;
//! what it means for a criterion is decided at classification time
//! (`fastvep_oncogenicity::sa_extract`). A value outside that list is refused
//! rather than stored: a new OncoKB category could mean anything, and an index
//! that kept it would be read as "no settled role" without anyone noticing.
//!
//! The list is pan-cancer. The SOP notes that a gene's role can depend on the
//! tumor type (EZH2); this index cannot express that, so the classifier reads
//! `ONCOGENE_AND_TSG` as an unsettled role until a run carries a tumor type.

use crate::common::GeneRecord;
use anyhow::{bail, Context, Result};
use std::collections::BTreeMap;
use std::io::BufRead;

const KNOWN_GENE_TYPES: &[&str] = &[
    "ONCOGENE",
    "TSG",
    "ONCOGENE_AND_TSG",
    "NEITHER",
    "INSUFFICIENT_EVIDENCE",
    "",
];

pub fn parse_oncokb_genes<R: BufRead>(reader: R) -> Result<Vec<GeneRecord>> {
    let mut lines = reader.lines().enumerate();
    let (_, header) = lines.next().context("empty OncoKB cancer gene list")?;
    let header = header.context("reading OncoKB cancer gene list header")?;
    let names: Vec<&str> = header.split('\t').map(str::trim).collect();
    let column = |name: &str| {
        names
            .iter()
            .position(|n| *n == name)
            .with_context(|| format!("OncoKB cancer gene list has no {name:?} column"))
    };
    let (gene_col, type_col) = (column("Hugo Symbol")?, column("Gene Type")?);

    let mut genes: BTreeMap<String, String> = BTreeMap::new();
    for (i, line) in lines {
        let line = line.context("reading OncoKB cancer gene list")?;
        let number = i + 1;
        if line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let cell = |c: usize| fields.get(c).map(|s| s.trim()).unwrap_or("");
        let gene = cell(gene_col);
        if gene.is_empty() {
            bail!("line {number}: no Hugo Symbol");
        }
        let gene_type = cell(type_col);
        if !KNOWN_GENE_TYPES.contains(&gene_type) {
            bail!("line {number}: {gene} has Gene Type {gene_type:?}, which this parser does not know");
        }
        if let Some(earlier) = genes.insert(gene.to_string(), gene_type.to_string()) {
            if earlier != gene_type {
                bail!("line {number}: {gene} is listed as {earlier:?} and as {gene_type:?}");
            }
        }
    }

    Ok(genes
        .into_iter()
        .map(|(gene, gene_type)| GeneRecord {
            gene_symbol: gene,
            json: serde_json::json!({ "geneType": gene_type }).to_string(),
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "Hugo Symbol\tEntrez Gene ID\tGRCh37 Isoform\tGRCh37 RefSeq\tGRCh38 Isoform\tGRCh38 RefSeq\tGene Type\tOncoKB Annotated";

    fn parse(rows: &[&str]) -> Result<Vec<GeneRecord>> {
        let text = std::iter::once(HEADER)
            .chain(rows.iter().copied())
            .collect::<Vec<_>>()
            .join("\n");
        parse_oncokb_genes(text.as_bytes())
    }

    fn gene_type(records: &[GeneRecord], gene: &str) -> String {
        let r = records.iter().find(|r| r.gene_symbol == gene).unwrap();
        let v: serde_json::Value = serde_json::from_str(&r.json).unwrap();
        v["geneType"].as_str().unwrap().to_string()
    }

    #[test]
    fn every_known_gene_type_is_kept_as_written() {
        let records = parse(&[
            "TP53\t7157\t\t\t\t\tTSG\tYes",
            "KRAS\t3845\t\t\t\t\tONCOGENE\tYes",
            "EZH2\t2146\t\t\t\t\tONCOGENE_AND_TSG\tYes",
            "CSF1R\t1436\t\t\t\t\tINSUFFICIENT_EVIDENCE\tYes",
            "ABC1\t1\t\t\t\t\tNEITHER\tYes",
            "XYZ1\t2\t\t\t\t\t\tNo",
        ])
        .unwrap();
        assert_eq!(records.len(), 6);
        assert_eq!(gene_type(&records, "TP53"), "TSG");
        assert_eq!(gene_type(&records, "EZH2"), "ONCOGENE_AND_TSG");
        assert_eq!(gene_type(&records, "XYZ1"), "");
    }

    #[test]
    fn an_unknown_gene_type_is_refused() {
        let err = parse(&["TP53\t7157\t\t\t\t\tPROBABLY_TSG\tYes"])
            .unwrap_err()
            .to_string();
        assert!(err.contains("PROBABLY_TSG"), "{err}");
    }

    #[test]
    fn a_gene_listed_twice_with_different_types_is_refused() {
        assert!(parse(&[
            "TP53\t7157\t\t\t\t\tTSG\tYes",
            "TP53\t7157\t\t\t\t\tONCOGENE\tYes",
        ])
        .is_err());
    }

    #[test]
    fn a_missing_column_is_named() {
        let err = parse_oncokb_genes(&b"Hugo Symbol\tEntrez Gene ID\n"[..])
            .unwrap_err()
            .to_string();
        assert!(err.contains("Gene Type"), "{err}");
    }
}
