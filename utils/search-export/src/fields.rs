use std::fmt::Display;

pub trait EntryType {
    type Fields: strum::IntoEnumIterator + Display;
    type HierarchicalField: strum::IntoEnumIterator + Display;

    fn entry_type() -> &'static str;
}

pub struct GeneEntry;
pub struct SequenceEntry;

impl EntryType for GeneEntry {
    type Fields = GeneFields;
    type HierarchicalField = SoRnaTreeField;

    fn entry_type() -> &'static str {
        "Gene"
    }
}

impl EntryType for SequenceEntry {
    type Fields = SequenceFields;
    type HierarchicalField = SoRnaTreeField;

    fn entry_type() -> &'static str {
        "Sequence"
    }
}

#[derive(strum_macros::EnumIter, Debug, PartialEq, strum_macros::Display)]
#[strum(serialize_all = "snake_case")]
pub enum SequenceFields {
    ShortUrs,
    Length,
    Organelle,
    ExpertDb,
    CommonName,
    Function,
    Gene,
    GeneSynonym,
    #[strum(serialize = "rna_type")]
    InsdcRNAType,
    Product,
    HasGenomicCoordinates,
    Md5,
    Author,
    PubTitle,
    PubId,
    PopularSpecies,
    Boost,
    LocusTag,
    StandardName,
    RfamFamilyName,
    RfamId,
    QcWarning,
    QcWarningFound,
    TaxString,
    InvovledIn,
    PartOf,
    Enables,
    ContributesTo,
    ColocalizesWith,
    HasGoAnnotations,
    GoAnnotationSource,
    HasInteractingProteins,
    InteractingProtein,
    HasInteractingRnas,
    HasConservedStructure,
    ConservedStructure,
    OverlapsWith,
    NoOverlapsWith,
    HasSecondaryStructure,
    SecondaryStructureModel,
    SecondaryStructureSource,
    Disease,
    Url,
    OrfSource,
    HasLitScan,
    HasLitsumm,
    HasEditingEvent,
    EditChromosome,
    EditLocations,
    EditRepeatType,
    SoRnaTypeName,
    SoRnaType,
}

#[derive(strum_macros::EnumIter, Debug, PartialEq, strum_macros::Display)]
#[strum(serialize_all = "snake_case")]
pub enum GeneFields {
    Length,
    ExpertDb,
    Gene,
    GeneSynonym,
    #[strum(serialize = "rna_type")]
    InsdcRNAType,
    HasGoAnnotations,
    HasGenomicCoordinates,
    Boost,
    StandardName,
    QcWarningFound,
    HasSecondaryStructure,
    HasLitScan,
    HasLitsumm,
    HasEditingEvent,
    TaxString,
    SoRnaTypeName,
}

#[derive(strum_macros::EnumIter, Debug, PartialEq, strum_macros::Display)]
#[strum(serialize_all = "snake_case")]
pub enum SoRnaTreeField {
    SoRnaType,
}

#[cfg(test)]
mod tests {
    use super::*;
    use strum::IntoEnumIterator;

    #[test]
    fn genes_export_tax_string() {
        assert!(GeneFields::iter().any(|f| f.to_string() == "tax_string"));
    }

    #[test]
    fn genes_do_not_export_removed_fields() {
        for removed in ["gene_member", "public_gene_name"] {
            assert!(!GeneFields::iter().any(|f| f.to_string() == removed), "{removed}");
        }
    }
}
