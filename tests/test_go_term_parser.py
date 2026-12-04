"""Unit tests for UniProtKB GO-term parsing and legacy cache sanitization.

Verifies that `UniversalProteinAnnotator` parses UniProtKB `GoTerm` and
`GoEvidenceType` properties separately by key so GO matching is exact, preserves
paired `go_annotations`, and separates evidence-source attribution tokens
(`BHF-UCL`, `GO_Central`, `UniProtKB-KW`, `Reactome`, etc.) when reading legacy
cached `*_domains.json` files.
"""

from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from data_processing.universal_protein_annotator import (
    KNOWN_GO_EVIDENCE_SOURCES,
    UniversalProteinAnnotator,
    is_go_evidence_source,
    parse_uniprot_go_xrefs,
    sanitize_cached_go_fields,
)


# Realistic UniProtKB REST JSON cross-reference payload shaped directly from P04637 (TP53)
P04637_SAMPLE_XREFS = [
    {
        "database": "GO",
        "id": "GO:0000785",
        "properties": [
            {"key": "GoTerm", "value": "C:chromatin"},
            {"key": "GoEvidenceType", "value": "IDA:BHF-UCL"},
        ],
    },
    {
        "database": "GO",
        "id": "GO:0005634",
        "properties": [
            {"key": "GoTerm", "value": "C:nucleus"},
            {"key": "GoEvidenceType", "value": "IDA:HPA"},
        ],
    },
    {
        "database": "GO",
        "id": "GO:0042802",
        "properties": [
            {"key": "GoTerm", "value": "F:identical protein binding"},
            {"key": "GoEvidenceType", "value": "IPI:IntAct"},
        ],
    },
    {
        "database": "GO",
        "id": "GO:0003700",
        "properties": [
            {"key": "GoTerm", "value": "F:DNA-binding transcription factor activity"},
            {"key": "GoEvidenceType", "value": "IEA:UniProtKB-KW"},
        ],
    },
    {
        "database": "GO",
        "id": "GO:0006977",
        "properties": [
            {"key": "GoTerm", "value": "P:DNA damage response, signal transduction by p53 class mediator"},
            {"key": "GoEvidenceType", "value": "TAS:Reactome"},
        ],
    },
    {
        "database": "GO",
        "id": "GO:0043565",
        "properties": [
            {"key": "GoTerm", "value": "F:sequence-specific DNA binding"},
            {"key": "GoEvidenceType", "value": "IBA:GO_Central"},
        ],
    },
    {
        "database": "GO",
        "id": "GO:0016604",
        "properties": [
            {"key": "GoTerm", "value": "C:nuclear body"},
            {"key": "GoEvidenceType", "value": "IEA:UniProtKB-SubCell"},
        ],
    },
    # Non-GO cross-reference should be ignored completely
    {
        "database": "Reactome",
        "id": "R-HSA-3700989",
        "properties": [{"key": "PathwayName", "value": "Transcriptional Regulation by TP53"}],
    },
]

# Representative UniProtKB/GOA evidence-source attribution tokens
OBSERVED_EVIDENCE_SOURCES = [
    "ARUK-UCL",
    "BHF-UCL",
    "CAFA",
    "ComplexPortal",
    "Ensembl",
    "GO_Central",
    "GOC",
    "HPA",
    "InterPro",
    "MGI",
    "NTNU_SB",
    "Reactome",
    "UniProtKB",
    "UniProtKB-KW",
    "UniProtKB-SubCell",
    "UOS_MCB",
]

# Real GO terms — including acronyms, hyphens, colons, and uppercase prefixes —
# that MUST NEVER be misclassified as evidence sources.
GENUINE_GO_TERMS = [
    "ATP binding",
    "GTPase activity",
    "DNA-binding transcription factor activity",
    "RNA polymerase II cis-regulatory region sequence-specific DNA binding",
    "MHC class II protein complex binding",
    "ERK1 and ERK2 cascade",
    "Wnt signaling pathway",
    "NAD(P)+:acceptor oxidoreductase activity",
    "identical protein binding",
    "protein heterodimerization activity",
    "chromatin",
    "nucleus",
    "collagen trimer",
    "voltage-gated potassium channel activity",
]


class TestParseUniprotGoXrefs:
    def test_separates_go_terms_from_evidence_sources(self):
        parsed = parse_uniprot_go_xrefs(P04637_SAMPLE_XREFS)

        assert parsed["go_ids"] == [
            "GO:0000785",
            "GO:0003700",
            "GO:0005634",
            "GO:0006977",
            "GO:0016604",
            "GO:0042802",
            "GO:0043565",
        ]
        assert parsed["go_terms"] == [
            "DNA damage response, signal transduction by p53 class mediator",
            "DNA-binding transcription factor activity",
            "chromatin",
            "identical protein binding",
            "nuclear body",
            "nucleus",
            "sequence-specific DNA binding",
        ]
        assert parsed["go_evidence_sources"] == [
            "BHF-UCL",
            "GO_Central",
            "HPA",
            "IntAct",
            "Reactome",
            "UniProtKB-KW",
            "UniProtKB-SubCell",
        ]
        # Zero leakage of evidence sources or non-GO pathway names into go_terms
        for src in parsed["go_evidence_sources"]:
            assert src not in parsed["go_terms"]
        assert "Transcriptional Regulation by TP53" not in parsed["go_terms"]

    def test_preserves_paired_go_annotations(self):
        parsed = parse_uniprot_go_xrefs(P04637_SAMPLE_XREFS)
        by_id = {ann["id"]: ann for ann in parsed["go_annotations"]}

        assert len(parsed["go_annotations"]) == 7
        assert by_id["GO:0000785"] == {
            "id": "GO:0000785",
            "aspect": "C",
            "term": "chromatin",
            "evidence_code": "IDA",
            "evidence_source": "BHF-UCL",
        }
        assert by_id["GO:0042802"] == {
            "id": "GO:0042802",
            "aspect": "F",
            "term": "identical protein binding",
            "evidence_code": "IPI",
            "evidence_source": "IntAct",
        }
        assert by_id["GO:0006977"]["aspect"] == "P"
        assert by_id["GO:0006977"]["evidence_code"] == "TAS"
        assert by_id["GO:0006977"]["evidence_source"] == "Reactome"

    def test_preserves_colons_inside_go_term_names(self):
        xrefs = [
            {
                "database": "GO",
                "id": "GO:0016651",
                "properties": [
                    {"key": "GoTerm", "value": "F:NAD(P)+:acceptor oxidoreductase activity"},
                    {"key": "GoEvidenceType", "value": "IEA:UniProtKB-EC"},
                ],
            }
        ]
        parsed = parse_uniprot_go_xrefs(xrefs)
        assert parsed["go_terms"] == ["NAD(P)+:acceptor oxidoreductase activity"]
        assert parsed["go_evidence_sources"] == ["UniProtKB-EC"]
        assert parsed["go_annotations"][0]["aspect"] == "F"

    def test_ignores_unknown_xref_property_keys(self):
        xrefs = [
            {
                "database": "GO",
                "id": "GO:0005515",
                "properties": [
                    {"key": "GoTerm", "value": "F:protein binding"},
                    {"key": "GoEvidenceType", "value": "IPI:MGI"},
                    {"key": "UnexpectedKey", "value": "X:ShouldNotAppear"},
                ],
            }
        ]
        parsed = parse_uniprot_go_xrefs(xrefs)
        assert parsed["go_terms"] == ["protein binding"]
        assert "ShouldNotAppear" not in parsed["go_terms"]

    def test_empty_and_none_inputs(self):
        for bad in (None, [], [None, {}]):
            parsed = parse_uniprot_go_xrefs(bad)
            assert parsed == {
                "go_ids": [],
                "go_terms": [],
                "go_evidence_sources": [],
                "go_annotations": [],
            }


class TestSanitizeCachedGoFields:
    @pytest.mark.parametrize("token", OBSERVED_EVIDENCE_SOURCES)
    def test_all_observed_evidence_sources_detected(self, token):
        assert is_go_evidence_source(token) is True
        assert token in KNOWN_GO_EVIDENCE_SOURCES

    @pytest.mark.parametrize("term", GENUINE_GO_TERMS)
    def test_genuine_go_terms_never_flagged_as_sources(self, term):
        assert is_go_evidence_source(term) is False

    def test_sanitizes_legacy_mixed_cache_entry_non_destructively(self):
        legacy_cache = {
            "uniprot_id": "P06865",
            "gene_name": "HEXA",
            "go_ids": ["GO:0005764", "GO:0046982"],
            "go_terms": OBSERVED_EVIDENCE_SOURCES + GENUINE_GO_TERMS + ["IDA:BHF-UCL", "F:beta-N-acetylhexosaminidase activity"],
        }
        original_terms_snapshot = list(legacy_cache["go_terms"])

        cleaned = sanitize_cached_go_fields(legacy_cache)

        # Input dict not mutated
        assert legacy_cache["go_terms"] == original_terms_snapshot
        # All evidence sources moved out of go_terms and captured in go_evidence_sources
        for src in OBSERVED_EVIDENCE_SOURCES:
            assert src not in cleaned["go_terms"]
            assert src in cleaned["go_evidence_sources"]
        # All genuine GO terms retained (including aspect-stripped legacy term)
        for term in GENUINE_GO_TERMS:
            assert term in cleaned["go_terms"]
        assert "beta-N-acetylhexosaminidase activity" in cleaned["go_terms"]
        assert "IDA:BHF-UCL" not in cleaned["go_terms"]
        assert cleaned["go_ids"] == ["GO:0005764", "GO:0046982"]
        assert cleaned["go_annotations"] == []

    def test_annotator_sanitizes_legacy_disk_cache_on_read(self, tmp_path: Path):
        legacy_file = tmp_path / "P04637_domains.json"
        legacy_payload = {
            "uniprot_id": "P04637",
            "gene_name": "TP53",
            "length": 393,
            "sequence": "MEEPQSDPSV",
            "function": "Acts as a tumor suppressor",
            "domains": [],
            "go_ids": ["GO:0000785", "GO:0042802"],
            "go_terms": ["chromatin", "identical protein binding", "BHF-UCL", "GO_Central", "UniProtKB-SubCell", "Reactome"],
        }
        legacy_file.write_text(json.dumps(legacy_payload), encoding="utf-8")

        annotator = UniversalProteinAnnotator(cache_dir=str(tmp_path))
        loaded = annotator.get_uniprot_features("P04637")

        assert loaded["go_terms"] == ["chromatin", "identical protein binding"]
        assert loaded["go_evidence_sources"] == ["BHF-UCL", "GO_Central", "Reactome", "UniProtKB-SubCell"]
        assert loaded["go_ids"] == ["GO:0000785", "GO:0042802"]

        nova_formatted = annotator._format_for_nova("TP53", legacy_payload)
        assert nova_formatted["go_terms"] == ["chromatin", "identical protein binding"]
        assert nova_formatted["go_evidence_sources"] == ["BHF-UCL", "GO_Central", "Reactome", "UniProtKB-SubCell"]

    def test_annotator_live_fetch_writes_clean_go_fields(self, tmp_path: Path):
        mock_response = MagicMock()
        mock_response.raise_for_status.return_value = None
        mock_response.json.return_value = {
            "sequence": {"value": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPS", "length": 37},
            "genes": [{"geneName": {"value": "TP53"}}],
            "comments": [{"commentType": "FUNCTION", "texts": [{"value": "Tumor suppressor."}]}],
            "features": [],
            "uniProtKBCrossReferences": P04637_SAMPLE_XREFS,
        }

        annotator = UniversalProteinAnnotator(cache_dir=str(tmp_path))
        with patch("data_processing.universal_protein_annotator.requests.get", return_value=mock_response), \
             patch.object(annotator, "_add_pfam_domains", return_value=None):
            features = annotator.get_uniprot_features("P04637")

        assert "BHF-UCL" not in features["go_terms"]
        assert "GO_Central" not in features["go_terms"]
        assert "chromatin" in features["go_terms"]
        assert "BHF-UCL" in features["go_evidence_sources"]
        assert len(features["go_annotations"]) == 7

        # Verify persisted cache JSON is clean on disk
        cached_on_disk = json.loads((tmp_path / "P04637_domains.json").read_text(encoding="utf-8"))
        assert cached_on_disk["go_terms"] == features["go_terms"]
        assert cached_on_disk["go_evidence_sources"] == features["go_evidence_sources"]
        assert cached_on_disk["go_annotations"] == features["go_annotations"]
