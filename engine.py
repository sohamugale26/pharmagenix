"""Core pharmacogenomic lookup and population risk engine for PharmaGenix India.

All clinical rules, allele functions, phenotypes, guidelines, frequencies, and
drug-gene interaction rules are loaded strictly from CSV files. Missing rows
return "Not covered by current data" rather than guessing.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pandas as pd

NOT_COVERED = "Not covered by current data"
DEFAULT_DATA_DIR = Path(__file__).parent / "data"


def _allele_sort_key(allele: str) -> tuple[int, int, str]:
    """Return a deterministic sort key for star alleles and non-star labels.

    Star alleles sort numerically before non-star labels (e.g., *1 < *2 < *3 < *15:02 < *17 < Negative).
    """
    cleaned = allele.strip()
    match = re.match(r"^\*(\d+)", cleaned)
    if match:
        return (0, int(match.group(1)), cleaned.lower())
    return (1, 0, cleaned.lower())


def normalize_diplotype(a1: str, a2: str) -> str:
    """Sort two alleles canonically so *3/*2 and *2/*3 map to the same key.

    Args:
        a1: First allele string (e.g., "*3" or "Negative").
        a2: Second allele string (e.g., "*2" or "*15:02").

    Returns:
        Canonical diplotype string joined by "/".
    """
    ordered = sorted([a1.strip(), a2.strip()], key=_allele_sort_key)
    return f"{ordered[0]}/{ordered[1]}"


def _classify_recommendation_color(recommendation: str) -> tuple[str, str]:
    """Map standardized recommendation text from guidelines.csv to a UI color tier."""
    text = recommendation.strip().lower()
    if text == NOT_COVERED.lower() or not text:
        return ("gray", "Not Covered")
    if text.startswith("avoid") or text.startswith("do not use"):
        return ("red", "Avoid")
    if text.startswith("adjust") or text.startswith("monitor") or text.startswith("consider"):
        return ("amber", "Adjust or Monitor")
    if text.startswith("standard"):
        return ("green", "Standard Dose")
    return ("amber", "Review Guideline")


class PharmaGenixEngine:
    """CSV-backed pharmacogenomic decision-support lookup engine."""

    def __init__(self, data_dir: str | Path = DEFAULT_DATA_DIR) -> None:
        self.data_dir = Path(data_dir)
        self.alleles_df = self._load_csv("alleles.csv")
        self.phenotypes_df = self._load_csv("phenotypes.csv")
        self.guidelines_df = self._load_csv("guidelines.csv")
        self.frequencies_df = self._load_csv("frequencies.csv")
        self.drugs_df = self._load_csv("drugs.csv")
        self.interactions_df = self._load_csv("interactions.csv")

        # Normalize diplotypes in memory so CSV row ordering never causes a miss.
        if not self.phenotypes_df.empty and "diplotype" in self.phenotypes_df.columns:
            self.phenotypes_df["normalized_diplotype"] = self.phenotypes_df["diplotype"].apply(
                self._normalize_diplotype_string
            )

    def _load_csv(self, filename: str) -> pd.DataFrame:
        """Load a CSV from data_dir, skipping comment lines and stripping whitespace."""
        path = self.data_dir / filename
        if not path.exists():
            return pd.DataFrame()
        df = pd.read_csv(path, comment="#", dtype=str).fillna("")
        for col in df.columns:
            df[col] = df[col].str.strip()
        if "frequency" in df.columns:
            df["frequency"] = pd.to_numeric(df["frequency"], errors="coerce")
        return df

    @staticmethod
    def _normalize_diplotype_string(diplotype: str) -> str:
        """Normalize an existing 'a1/a2' diplotype string."""
        parts = [p.strip() for p in diplotype.split("/") if p.strip()]
        if len(parts) == 2:
            return normalize_diplotype(parts[0], parts[1])
        return diplotype.strip()

    # ------------------------------------------------------------------
    # Metadata helpers for UI dropdowns (strictly CSV-driven)
    # ------------------------------------------------------------------
    def get_available_genes(self) -> list[str]:
        """Return sorted unique genes present in alleles.csv."""
        if self.alleles_df.empty:
            return []
        return sorted(self.alleles_df["gene"].unique().tolist())

    def get_alleles_for_gene(self, gene: str) -> list[str]:
        """Return sorted alleles for a given gene from alleles.csv."""
        if self.alleles_df.empty:
            return []
        subset = self.alleles_df[self.alleles_df["gene"].str.upper() == gene.strip().upper()]
        return sorted(subset["allele"].unique().tolist(), key=_allele_sort_key)

    def get_drugs_for_gene(self, gene: str | None = None) -> list[str]:
        """Return drugs from drugs.csv, optionally filtered by gene."""
        if self.drugs_df.empty:
            return []
        df = self.drugs_df
        if gene:
            df = df[df["gene"].str.upper() == gene.strip().upper()]
        return sorted(df["drug"].unique().tolist())

    def get_gene_for_drug(self, drug: str) -> str | None:
        """Look up the primary gene associated with a drug in drugs.csv."""
        if self.drugs_df.empty:
            return None
        match = self.drugs_df[self.drugs_df["drug"].str.lower() == drug.strip().lower()]
        if match.empty:
            return None
        return str(match.iloc[0]["gene"])

    def get_available_populations(self) -> list[str]:
        """Return sorted unique populations from frequencies.csv."""
        if self.frequencies_df.empty:
            return []
        return sorted(self.frequencies_df["population"].unique().tolist())

    def get_all_known_medications(self) -> list[str]:
        """Return sorted medication names from interactions.csv and drugs.csv."""
        meds: set[str] = set()
        if not self.interactions_df.empty:
            meds.update(self.interactions_df["inhibitor_drug"].tolist())
        if not self.drugs_df.empty:
            meds.update(self.drugs_df["drug"].tolist())
        return sorted(m for m in meds if m)

    def is_preemptive_high_risk_drug(self, drug: str) -> bool:
        """Check whether guidelines.csv contains an Avoid-tier warning for this drug."""
        if self.guidelines_df.empty:
            return False
        matches = self.guidelines_df[self.guidelines_df["drug"].str.lower() == drug.strip().lower()]
        for rec in matches["recommendation"]:
            color, _ = _classify_recommendation_color(rec)
            if color == "red":
                return True
        return False

    # ------------------------------------------------------------------
    # Core Clinical Lookup Functions
    # ------------------------------------------------------------------
    def _get_allele_function(self, gene: str, allele: str) -> str:
        """Look up a single allele's function from alleles.csv."""
        if self.alleles_df.empty:
            return NOT_COVERED
        match = self.alleles_df[
            (self.alleles_df["gene"].str.upper() == gene.strip().upper())
            & (self.alleles_df["allele"].str.lower() == allele.strip().lower())
        ]
        if match.empty:
            return NOT_COVERED
        return str(match.iloc[0]["function"])

    def get_phenotype(self, gene: str, a1: str, a2: str) -> dict[str, Any]:
        """Look up the phenotype or HLA-B carrier status for a gene and allele pair.

        Args:
            gene: Gene symbol (e.g., "CYP2C19", "HLA-B").
            a1: First allele.
            a2: Second allele.

        Returns:
            Dict containing phenotype result, normalized diplotype, allele functions,
            found flag, and an explanatory reason string.
        """
        gene_clean = gene.strip()
        diplotype = normalize_diplotype(a1, a2)
        fn1 = self._get_allele_function(gene_clean, a1)
        fn2 = self._get_allele_function(gene_clean, a2)

        allele_summary = f"{a1.strip()} ({fn1}) + {a2.strip()} ({fn2})"

        if self.phenotypes_df.empty:
            return {
                "gene": gene_clean,
                "diplotype": diplotype,
                "phenotype": NOT_COVERED,
                "allele_functions": {a1.strip(): fn1, a2.strip(): fn2},
                "found": False,
                "reason": f"Alleles: {allele_summary} -> Diplotype: {diplotype} -> Phenotype: {NOT_COVERED}.",
            }

        match = self.phenotypes_df[
            (self.phenotypes_df["gene"].str.upper() == gene_clean.upper())
            & (self.phenotypes_df["normalized_diplotype"].str.lower() == diplotype.lower())
        ]

        if match.empty:
            return {
                "gene": gene_clean,
                "diplotype": diplotype,
                "phenotype": NOT_COVERED,
                "allele_functions": {a1.strip(): fn1, a2.strip(): fn2},
                "found": False,
                "reason": (
                    f"Alleles: {allele_summary} -> Normalized diplotype: {diplotype} -> "
                    f"Phenotype: {NOT_COVERED} (no matching row in phenotypes.csv)."
                ),
            }

        phenotype = str(match.iloc[0]["phenotype"])
        status_label = "Carrier status" if gene_clean.upper().startswith("HLA") else "Phenotype"
        return {
            "gene": gene_clean,
            "diplotype": diplotype,
            "phenotype": phenotype,
            "allele_functions": {a1.strip(): fn1, a2.strip(): fn2},
            "found": True,
            "reason": (
                f"Alleles: {allele_summary} -> Normalized diplotype: {diplotype} -> "
                f"{status_label}: {phenotype} (matched in phenotypes.csv)."
            ),
        }

    def get_recommendation(self, gene: str, drug: str, phenotype: str) -> dict[str, Any]:
        """Look up prescribing recommendation, evidence level, and alternatives.

        Args:
            gene: Gene symbol.
            drug: Planned drug name.
            phenotype: Phenotype or HLA carrier status string ("Positive"/"Negative").

        Returns:
            Dict containing recommendation, evidence, alternatives, drug_class,
            color/label, found flag, and reason string.
        """
        gene_clean = gene.strip()
        drug_clean = drug.strip()
        pheno_clean = phenotype.strip()

        # Look up alternatives and drug class from drugs.csv
        alternatives: list[str] = []
        drug_class = NOT_COVERED
        if not self.drugs_df.empty:
            drug_match = self.drugs_df[
                (self.drugs_df["gene"].str.upper() == gene_clean.upper())
                & (self.drugs_df["drug"].str.lower() == drug_clean.lower())
            ]
            if not drug_match.empty:
                drug_class = str(drug_match.iloc[0]["drug_class"])
                raw_alts = str(drug_match.iloc[0]["alternatives"])
                alternatives = [alt.strip() for alt in raw_alts.split(";") if alt.strip()]

        if pheno_clean == NOT_COVERED or self.guidelines_df.empty:
            return {
                "gene": gene_clean,
                "drug": drug_clean,
                "phenotype": pheno_clean,
                "recommendation": NOT_COVERED,
                "evidence": NOT_COVERED,
                "drug_class": drug_class,
                "alternatives": alternatives,
                "color": "gray",
                "action_label": "Not Covered",
                "found": False,
                "reason": (
                    f"Guideline lookup for {gene_clean} + {drug_clean} ({pheno_clean}): {NOT_COVERED}."
                ),
            }

        guide_match = self.guidelines_df[
            (self.guidelines_df["gene"].str.upper() == gene_clean.upper())
            & (self.guidelines_df["drug"].str.lower() == drug_clean.lower())
            & (self.guidelines_df["phenotype"].str.lower() == pheno_clean.lower())
        ]

        if guide_match.empty:
            return {
                "gene": gene_clean,
                "drug": drug_clean,
                "phenotype": pheno_clean,
                "recommendation": NOT_COVERED,
                "evidence": NOT_COVERED,
                "drug_class": drug_class,
                "alternatives": alternatives,
                "color": "gray",
                "action_label": "Not Covered",
                "found": False,
                "reason": (
                    f"Guideline lookup for {gene_clean} + {drug_clean} ({pheno_clean}): "
                    f"{NOT_COVERED} (no matching row in guidelines.csv)."
                ),
            }

        row = guide_match.iloc[0]
        recommendation = str(row["recommendation"])
        evidence = str(row["evidence"])
        color, action_label = _classify_recommendation_color(recommendation)

        return {
            "gene": gene_clean,
            "drug": drug_clean,
            "phenotype": pheno_clean,
            "recommendation": recommendation,
            "evidence": evidence,
            "drug_class": drug_class,
            "alternatives": alternatives,
            "color": color,
            "action_label": action_label,
            "found": True,
            "reason": (
                f"Guideline ({gene_clean} + {drug_clean}, {pheno_clean}): "
                f"{action_label} [{evidence}]."
            ),
        }

    def evaluate_patient(self, gene: str, a1: str, a2: str, drug: str) -> dict[str, Any]:
        """Run the full allele -> diplotype -> phenotype -> guideline chain."""
        pheno_res = self.get_phenotype(gene, a1, a2)
        rec_res = self.get_recommendation(gene, drug, pheno_res["phenotype"])
        full_reason = f"{pheno_res['reason']} | {rec_res['reason']}"
        return {
            "phenotype_result": pheno_res,
            "recommendation_result": rec_res,
            "reason": full_reason,
        }

    def check_interactions(
        self, drug_list: list[str], target_gene: str | None = None
    ) -> dict[str, Any]:
        """Flag known enzyme inhibitors from interactions.csv that may cause phenoconversion.

        Args:
            drug_list: List of current concomitant medications.
            target_gene: Optional gene to highlight relevance against.

        Returns:
            Dict with matched interaction rules, boolean flag, and reason string.
        """
        cleaned_drugs = [d.strip() for d in drug_list if d.strip()]
        if not cleaned_drugs or self.interactions_df.empty:
            return {
                "interactions": [],
                "has_interactions": False,
                "reason": "No enzyme inhibitor interactions found in interactions.csv for current medicines.",
            }

        lower_set = {d.lower() for d in cleaned_drugs}
        matches = self.interactions_df[
            self.interactions_df["inhibitor_drug"].str.lower().isin(lower_set)
        ]

        flagged: list[dict[str, Any]] = []
        for _, row in matches.iterrows():
            affected = str(row["affected_gene"])
            relevant_to_target = (
                target_gene is not None and affected.upper() == target_gene.strip().upper()
            )
            flagged.append(
                {
                    "inhibitor_drug": str(row["inhibitor_drug"]),
                    "affected_gene": affected,
                    "severity": str(row["severity"]),
                    "effect": str(row["effect"]),
                    "affects_selected_gene": relevant_to_target,
                }
            )

        if not flagged:
            return {
                "interactions": [],
                "has_interactions": False,
                "reason": (
                    f"Checked {len(cleaned_drugs)} current medicine(s) against interactions.csv: "
                    "no enzyme inhibitors flagged."
                ),
            }

        summary_items = [f"{item['inhibitor_drug']} ({item['affected_gene']} inhibitor)" for item in flagged]
        return {
            "interactions": flagged,
            "has_interactions": True,
            "reason": (
                f"Flagged {len(flagged)} phenoconversion rule(s) from interactions.csv: "
                + ", ".join(summary_items)
                + "."
            ),
        }

    def population_risk(
        self, gene: str, population: str, drug: str | None = None
    ) -> dict[str, Any]:
        """Estimate phenotype and risky genotype shares using Hardy-Weinberg equilibrium.

        Assumes Hardy-Weinberg equilibrium: homozygote probability = p^2,
        heterozygote probability = 2pq.

        Args:
            gene: Gene symbol.
            population: Population name as listed in frequencies.csv.
            drug: Optional drug name to classify risky phenotypes via guidelines.csv.

        Returns:
            Dict with phenotype percentages, risky percentage, disclaimer label,
            found flag, and explanatory reason string.
        """
        gene_clean = gene.strip()
        pop_clean = population.strip()
        disclaimer = "Population estimate only (Hardy-Weinberg assumption) — not a patient diagnosis."

        if self.frequencies_df.empty:
            return {
                "gene": gene_clean,
                "population": pop_clean,
                "phenotype_distribution": {},
                "risky_percentage": 0.0,
                "disclaimer": disclaimer,
                "found": False,
                "reason": f"Population frequency lookup for {gene_clean} in {pop_clean}: {NOT_COVERED}.",
            }

        subset = self.frequencies_df[
            (self.frequencies_df["gene"].str.upper() == gene_clean.upper())
            & (self.frequencies_df["population"].str.lower() == pop_clean.lower())
        ]

        if subset.empty:
            return {
                "gene": gene_clean,
                "population": pop_clean,
                "phenotype_distribution": {},
                "risky_percentage": 0.0,
                "disclaimer": disclaimer,
                "found": False,
                "reason": (
                    f"No allele frequency rows found for {gene_clean} in {pop_clean}: {NOT_COVERED}."
                ),
            }

        alleles = subset[["allele", "frequency"]].dropna().to_dict("records")
        phenotype_probs: dict[str, float] = {}

        # Hardy-Weinberg: p^2 for homozygotes (i == j), 2pq for heterozygotes (i < j)
        for i, row_i in enumerate(alleles):
            a_i = str(row_i["allele"])
            p_i = float(row_i["frequency"])
            for j in range(i, len(alleles)):
                row_j = alleles[j]
                a_j = str(row_j["allele"])
                p_j = float(row_j["frequency"])
                prob = (p_i * p_i) if i == j else (2.0 * p_i * p_j)
                if prob <= 0:
                    continue
                pheno_info = self.get_phenotype(gene_clean, a_i, a_j)
                pheno_label = pheno_info["phenotype"]
                phenotype_probs[pheno_label] = phenotype_probs.get(pheno_label, 0.0) + prob

        # Convert probabilities to percentages
        phenotype_pct = {k: round(v * 100.0, 2) for k, v in phenotype_probs.items()}

        # Determine which phenotypes are "risky" (adjust/avoid in guidelines.csv, or non-normal/positive)
        risky_phenotypes: set[str] = set()
        if drug:
            for pheno in phenotype_pct:
                rec = self.get_recommendation(gene_clean, drug, pheno)
                if rec["color"] in ("red", "amber"):
                    risky_phenotypes.add(pheno)
        else:
            for pheno in phenotype_pct:
                low = pheno.lower()
                if any(term in low for term in ("poor", "intermediate", "rapid", "ultrarapid", "positive")):
                    risky_phenotypes.add(pheno)

        risky_pct = round(sum(phenotype_pct[p] for p in risky_phenotypes), 2)
        sources = sorted(set(subset["source"].tolist()))

        return {
            "gene": gene_clean,
            "population": pop_clean,
            "drug": drug,
            "phenotype_distribution": phenotype_pct,
            "risky_phenotypes": sorted(risky_phenotypes),
            "risky_percentage": risky_pct,
            "sources": sources,
            "disclaimer": disclaimer,
            "found": True,
            "reason": (
                f"Calculated Hardy-Weinberg diplotype probabilities (p^2 and 2pq) from "
                f"{len(alleles)} allele(s) for {gene_clean} in {pop_clean}. "
                f"Estimated actionable/risky share: {risky_pct}%. {disclaimer}"
            ),
        }

    def get_frequency_comparison(self, gene: str) -> pd.DataFrame:
        """Return allele frequency table across populations for a gene."""
        if self.frequencies_df.empty:
            return pd.DataFrame()
        return self.frequencies_df[
            self.frequencies_df["gene"].str.upper() == gene.strip().upper()
        ].copy()


# ------------------------------------------------------------------
# Module-level convenience functions matching the required API
# ------------------------------------------------------------------
_DEFAULT_ENGINE: PharmaGenixEngine | None = None


def _engine() -> PharmaGenixEngine:
    global _DEFAULT_ENGINE
    if _DEFAULT_ENGINE is None:
        _DEFAULT_ENGINE = PharmaGenixEngine()
    return _DEFAULT_ENGINE


def get_phenotype(gene: str, a1: str, a2: str) -> dict[str, Any]:
    """Module-level wrapper for PharmaGenixEngine.get_phenotype."""
    return _engine().get_phenotype(gene, a1, a2)


def get_recommendation(gene: str, drug: str, phenotype: str) -> dict[str, Any]:
    """Module-level wrapper for PharmaGenixEngine.get_recommendation."""
    return _engine().get_recommendation(gene, drug, phenotype)


def check_interactions(drug_list: list[str], target_gene: str | None = None) -> dict[str, Any]:
    """Module-level wrapper for PharmaGenixEngine.check_interactions."""
    return _engine().check_interactions(drug_list, target_gene=target_gene)


def population_risk(gene: str, population: str, drug: str | None = None) -> dict[str, Any]:
    """Module-level wrapper for PharmaGenixEngine.population_risk."""
    return _engine().population_risk(gene, population, drug=drug)
