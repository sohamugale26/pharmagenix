"""Streamlit interface for PharmaGenix India.

No patient data is stored or logged. All pharmacogenomic lookups are delegated
to engine.py, which reads exclusively from CSV files in data/.
"""

from __future__ import annotations

from typing import Any

import plotly.express as px
import streamlit as st
from fpdf import FPDF

from engine import NOT_COVERED, PharmaGenixEngine

FOOTER_TEXT = (
    "Decision-support tool only. Not clinically validated. "
    "Final prescribing decisions rest with the clinician. No patient data is stored."
)

# 5 synthetic demo patients (for demonstration only; not real patient records)
DEMO_PATIENTS: list[dict[str, Any]] = [
    {
        "label": "Demo 1: Rajesh (58M) - CYP2C19 *2/*2 + Clopidogrel",
        "age": 58,
        "weight": 74.0,
        "sex": "Male",
        "meds": ["Omeprazole"],
        "gene": "CYP2C19",
        "a1": "*2",
        "a2": "*2",
        "drug": "Clopidogrel",
    },
    {
        "label": "Demo 2: Priya (32F) - HLA-B *15:02/Negative + Carbamazepine",
        "age": 32,
        "weight": 58.0,
        "sex": "Female",
        "meds": [],
        "gene": "HLA-B",
        "a1": "*15:02",
        "a2": "Negative",
        "drug": "Carbamazepine",
    },
    {
        "label": "Demo 3: Amit (64M) - CYP2C19 *1/*2 + Clopidogrel",
        "age": 64,
        "weight": 80.0,
        "sex": "Male",
        "meds": ["Esomeprazole"],
        "gene": "CYP2C19",
        "a1": "*1",
        "a2": "*2",
        "drug": "Clopidogrel",
    },
    {
        "label": "Demo 4: Meena (45F) - CYP2C19 *1/*1 + Clopidogrel",
        "age": 45,
        "weight": 62.0,
        "sex": "Female",
        "meds": ["Fluoxetine"],
        "gene": "CYP2C19",
        "a1": "*1",
        "a2": "*1",
        "drug": "Clopidogrel",
    },
    {
        "label": "Demo 5: Vikram (27M) - HLA-B Negative/Negative + Carbamazepine",
        "age": 27,
        "weight": 70.0,
        "sex": "Male",
        "meds": [],
        "gene": "HLA-B",
        "a1": "Negative",
        "a2": "Negative",
        "drug": "Carbamazepine",
    },
]

COLOR_STYLES: dict[str, dict[str, str]] = {
    "green": {"bg": "#e8f5e9", "border": "#2e7d32", "text": "#1b5e20", "badge": "STANDARD DOSE"},
    "amber": {"bg": "#fff8e1", "border": "#f57f17", "text": "#e65100", "badge": "ADJUST OR MONITOR"},
    "red": {"bg": "#ffebee", "border": "#c62828", "text": "#b71c1c", "badge": "AVOID"},
    "gray": {"bg": "#f5f5f5", "border": "#616161", "text": "#424242", "badge": "NOT COVERED"},
}


@st.cache_resource
def load_engine() -> PharmaGenixEngine:
    """Initialize and cache the CSV-backed engine."""
    return PharmaGenixEngine()


def init_session_state(engine: PharmaGenixEngine) -> None:
    """Initialize ephemeral in-memory UI defaults."""
    genes = engine.get_available_genes()
    default_gene = genes[0] if genes else ""
    alleles = engine.get_alleles_for_gene(default_gene) if default_gene else []
    drugs = engine.get_drugs_for_gene(default_gene) if default_gene else []

    defaults: dict[str, Any] = {
        "age": 50,
        "weight": 68.0,
        "sex": "Male",
        "current_meds": [],
        "selected_gene": default_gene,
        "allele_1": alleles[0] if alleles else "",
        "allele_2": alleles[0] if alleles else "",
        "selected_drug": drugs[0] if drugs else "",
    }
    for key, val in defaults.items():
        if key not in st.session_state:
            st.session_state[key] = val


def apply_demo_patient(demo: dict[str, Any]) -> None:
    """Populate session state from a synthetic demo patient profile."""
    st.session_state["age"] = demo["age"]
    st.session_state["weight"] = demo["weight"]
    st.session_state["sex"] = demo["sex"]
    st.session_state["current_meds"] = demo["meds"]
    st.session_state["selected_gene"] = demo["gene"]
    st.session_state["allele_1"] = demo["a1"]
    st.session_state["allele_2"] = demo["a2"]
    st.session_state["selected_drug"] = demo["drug"]


def build_text_report(
    patient_info: dict[str, Any],
    eval_result: dict[str, Any],
    interaction_result: dict[str, Any],
) -> str:
    """Generate a plain-text one-page clinical decision-support summary."""
    pheno = eval_result["phenotype_result"]
    rec = eval_result["recommendation_result"]
    alts = ", ".join(rec["alternatives"]) if rec["alternatives"] else NOT_COVERED

    lines = [
        "PHARMAGENIX INDIA - PHARMACOGENOMIC DECISION-SUPPORT REPORT",
        "=" * 62,
        f"Patient Context: Age {patient_info['age']} yrs | Weight {patient_info['weight']} kg | Sex: {patient_info['sex']}",
        f"Current Medicines: {', '.join(patient_info['meds']) if patient_info['meds'] else 'None listed'}",
        "-" * 62,
        f"Gene:            {pheno['gene']}",
        f"Planned Drug:    {rec['drug']} ({rec['drug_class']})",
        f"Diplotype:       {pheno['diplotype']}",
        f"Phenotype/Status:{pheno['phenotype']}",
        f"Action Tier:     {rec['action_label'].upper()}",
        f"Recommendation:  {rec['recommendation']}",
        f"Evidence Level:  {rec['evidence']}",
        f"Alternatives:    {alts}",
        "-" * 62,
        "REASON CHAIN (Alleles -> Diplotype -> Phenotype -> Guideline):",
        eval_result["reason"],
        "-" * 62,
        "PHENOCONVERSION / ENZYME INHIBITOR SCREEN:",
        interaction_result["reason"],
    ]
    for item in interaction_result["interactions"]:
        lines.append(
            f"  - {item['inhibitor_drug']} ({item['severity']} {item['affected_gene']} inhibitor): {item['effect']}"
        )
    lines.extend(["=" * 62, FOOTER_TEXT])
    return "\n".join(lines)


def build_pdf_report(report_text: str) -> bytes:
    """Render the plain-text report into a clean single-page PDF."""
    pdf = FPDF()
    pdf.set_auto_page_break(auto=True, margin=15)
    pdf.add_page()
    pdf.set_font("Helvetica", size=10)
    # Encode safely to latin-1 so special characters never raise errors
    safe_text = report_text.encode("latin-1", "replace").decode("latin-1")
    for line in safe_text.splitlines():
        pdf.multi_cell(0, 6, line)
    return bytes(pdf.output())


def render_recommendation_card(rec: dict[str, Any]) -> None:
    """Display a color-coded clinical recommendation card."""
    style = COLOR_STYLES.get(rec["color"], COLOR_STYLES["gray"])
    st.markdown(
        f"""
        <div style="
            background-color: {style['bg']};
            border-left: 6px solid {style['border']};
            padding: 1rem 1.25rem;
            border-radius: 6px;
            margin-bottom: 1rem;
        ">
            <div style="font-weight: 700; color: {style['text']}; font-size: 0.9rem; letter-spacing: 0.05em;">
                {style['badge']}
            </div>
            <div style="font-size: 1.1rem; color: #111; margin-top: 0.35rem;">
                {rec['recommendation']}
            </div>
            <div style="font-size: 0.85rem; color: #444; margin-top: 0.5rem;">
                <strong>Evidence:</strong> {rec['evidence']}
            </div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def render_footer() -> None:
    """Render the mandatory disclaimer footer."""
    st.divider()
    st.caption(FOOTER_TEXT)


def main() -> None:
    st.set_page_config(
        page_title="PharmaGenix India",
        page_icon="🧬",
        layout="wide",
    )

    engine = load_engine()
    init_session_state(engine)

    st.title("PharmaGenix India")
    st.caption(
        "Pharmacogenomic Decision-Support Advisor for Personalized Prescribing in the Indian Population (CPIC-aligned CSV engine)"
    )

    # ------------------------------------------------------------------
    # Sidebar: Patient context & 5 one-click synthetic demo patients
    # ------------------------------------------------------------------
    with st.sidebar:
        st.header("Patient Context")
        st.number_input("Age (years)", min_value=0, max_value=120, key="age")
        st.number_input("Weight (kg)", min_value=1.0, max_value=250.0, step=1.0, key="weight")
        st.selectbox("Sex", options=["Male", "Female", "Other"], key="sex")
        st.multiselect(
            "Current Medicines (inhibitor screen)",
            options=engine.get_all_known_medications(),
            key="current_meds",
        )

        st.divider()
        st.subheader("Quick-Load Synthetic Patients")
        st.caption("One-click demo cases (synthetic data):")
        for idx, demo in enumerate(DEMO_PATIENTS):
            st.button(
                demo["label"],
                key=f"demo_btn_{idx}",
                use_container_width=True,
                on_click=apply_demo_patient,
                args=(demo,),
            )

    # ------------------------------------------------------------------
    # Main Navigation Tabs
    # ------------------------------------------------------------------
    tab_mode1, tab_mode2, tab_india = st.tabs(
        [
            "Mode 1: Patient Has a Result",
            "Mode 2: No Test Yet (Population Risk)",
            "India vs Reference Frequencies",
        ]
    )

    # ==================================================================
    # MODE 1: Patient has a genotype result
    # ==================================================================
    with tab_mode1:
        st.subheader("Genotype-Guided Prescribing Report")
        genes = engine.get_available_genes()
        if not genes:
            st.error("No gene data found in data/alleles.csv.")
        else:
            col1, col2, col3, col4 = st.columns(4)
            with col1:
                selected_gene = st.selectbox("Gene", options=genes, key="selected_gene")

            alleles = engine.get_alleles_for_gene(selected_gene)
            if st.session_state.get("allele_1") not in alleles and alleles:
                st.session_state["allele_1"] = alleles[0]
            if st.session_state.get("allele_2") not in alleles and alleles:
                st.session_state["allele_2"] = alleles[0]

            with col2:
                allele_1 = st.selectbox("Allele 1", options=alleles, key="allele_1")
            with col3:
                allele_2 = st.selectbox("Allele 2", options=alleles, key="allele_2")

            all_drugs = engine.get_drugs_for_gene()
            gene_drugs = engine.get_drugs_for_gene(selected_gene)
            drug_options = gene_drugs + [d for d in all_drugs if d not in gene_drugs]
            if st.session_state.get("selected_drug") not in drug_options and drug_options:
                st.session_state["selected_drug"] = drug_options[0]

            with col4:
                selected_drug = st.selectbox("Planned Drug", options=drug_options, key="selected_drug")

            eval_result = engine.evaluate_patient(selected_gene, allele_1, allele_2, selected_drug)
            pheno_res = eval_result["phenotype_result"]
            rec_res = eval_result["recommendation_result"]
            interaction_res = engine.check_interactions(
                st.session_state["current_meds"], target_gene=selected_gene
            )

            render_recommendation_card(rec_res)

            # Reason Chain Display
            st.markdown("#### Reason Chain")
            c1, c2, c3, c4 = st.columns(4)
            fn_text = " | ".join(f"{k}: {v}" for k, v in pheno_res["allele_functions"].items())
            c1.metric("1. Alleles", f"{allele_1}, {allele_2}")
            c1.caption(fn_text)
            c2.metric("2. Diplotype", pheno_res["diplotype"])
            c3.metric("3. Phenotype / Status", pheno_res["phenotype"])
            c4.metric("4. Guideline Action", rec_res["action_label"])

            st.info(f"**Step-by-step rationale:** {eval_result['reason']}")

            # Alternatives & Drug Metadata
            col_alt, col_int = st.columns(2)
            with col_alt:
                st.markdown("#### Alternatives & Drug Details")
                st.write(f"**Drug Class:** {rec_res['drug_class']}")
                if rec_res["alternatives"]:
                    st.write("**Potential Alternatives (from drugs.csv):**")
                    for alt in rec_res["alternatives"]:
                        st.markdown(f"- {alt}")
                else:
                    st.write(f"**Alternatives:** {NOT_COVERED}")

            with col_int:
                st.markdown("#### Phenoconversion / Inhibitor Check")
                if interaction_res["has_interactions"]:
                    for item in interaction_res["interactions"]:
                        prefix = "⚠️ **[Affects Selected Gene]** " if item["affects_selected_gene"] else "ℹ️ "
                        st.warning(
                            f"{prefix}**{item['inhibitor_drug']}** ({item['severity']} {item['affected_gene']} inhibitor): "
                            f"{item['effect']}"
                        )
                else:
                    st.success(interaction_res["reason"])

            # Report Downloads (TXT & PDF)
            patient_info = {
                "age": st.session_state["age"],
                "weight": st.session_state["weight"],
                "sex": st.session_state["sex"],
                "meds": st.session_state["current_meds"],
            }
            report_text = build_text_report(patient_info, eval_result, interaction_res)
            report_pdf = build_pdf_report(report_text)

            st.markdown("#### Export One-Page Report")
            dl_col1, dl_col2 = st.columns(2)
            with dl_col1:
                st.download_button(
                    label="Download Report (PDF)",
                    data=report_pdf,
                    file_name=f"pharmagenix_{selected_gene}_{selected_drug}.pdf".lower(),
                    mime="application/pdf",
                    use_container_width=True,
                )
            with dl_col2:
                st.download_button(
                    label="Download Report (TXT)",
                    data=report_text,
                    file_name=f"pharmagenix_{selected_gene}_{selected_drug}.txt".lower(),
                    mime="text/plain",
                    use_container_width=True,
                )

    # ==================================================================
    # MODE 2: No test yet (Hardy-Weinberg population risk)
    # ==================================================================
    with tab_mode2:
        st.subheader("Pre-Test Population Risk Estimator")
        pops = engine.get_available_populations()
        drugs = engine.get_drugs_for_gene()

        col_p, col_d = st.columns(2)
        with col_p:
            chosen_pop = st.selectbox("Population", options=pops, key="mode2_pop")
        with col_d:
            chosen_drug = st.selectbox("Planned Drug", options=drugs, key="mode2_drug")

        mapped_gene = engine.get_gene_for_drug(chosen_drug)
        if not mapped_gene:
            st.warning(NOT_COVERED)
        else:
            pop_res = engine.population_risk(mapped_gene, chosen_pop, drug=chosen_drug)
            if not pop_res["found"]:
                st.warning(pop_res["reason"])
            else:
                if engine.is_preemptive_high_risk_drug(chosen_drug):
                    st.error(
                        "**Testing before the first dose is recommended** — "
                        f"guidelines.csv lists an Avoid-level risk for {chosen_drug} ({mapped_gene})."
                    )

                st.metric(
                    label=f"Estimated Actionable / Risky Genotypes ({mapped_gene} in {chosen_pop})",
                    value=f"{pop_res['risky_percentage']}%",
                )
                st.caption(pop_res["disclaimer"])

                dist_items = [
                    {
                        "Phenotype / Status": pheno,
                        "Expected Population (%)": pct,
                        "Category": "Risky / Actionable" if pheno in pop_res["risky_phenotypes"] else "Standard / Other",
                    }
                    for pheno, pct in pop_res["phenotype_distribution"].items()
                ]
                fig = px.bar(
                    dist_items,
                    x="Phenotype / Status",
                    y="Expected Population (%)",
                    color="Category",
                    text="Expected Population (%)",
                    color_discrete_map={
                        "Risky / Actionable": "#d32f2f",
                        "Standard / Other": "#2e7d32",
                    },
                    title=f"Expected {mapped_gene} Phenotype Distribution in {chosen_pop} (Hardy-Weinberg Estimate)",
                )
                fig.update_traces(texttemplate="%{text:.2f}%", textposition="outside")
                fig.update_layout(yaxis_range=[0, 105])
                st.plotly_chart(fig, use_container_width=True)
                st.info(pop_res["reason"])

    # ==================================================================
    # TAB 3: India vs Reference Allele Frequencies
    # ==================================================================
    with tab_india:
        st.subheader("Allele Frequency Comparison: Indian vs Reference Population")
        comp_gene = st.selectbox("Select Gene to Compare", options=engine.get_available_genes(), key="comp_gene")
        comp_df = engine.get_frequency_comparison(comp_gene)

        if comp_df.empty:
            st.warning(NOT_COVERED)
        else:
            comp_df["Frequency (%)"] = (comp_df["frequency"] * 100.0).round(2)
            fig_comp = px.bar(
                comp_df,
                x="allele",
                y="Frequency (%)",
                color="population",
                barmode="group",
                text="Frequency (%)",
                title=f"{comp_gene} Allele Frequencies: Indian vs Reference",
                labels={"allele": "Allele", "population": "Population"},
            )
            fig_comp.update_traces(texttemplate="%{text:.2f}%", textposition="outside")
            fig_comp.update_layout(yaxis_range=[0, 105])
            st.plotly_chart(fig_comp, use_container_width=True)

            st.markdown("#### Underlying Frequency Data (from `data/frequencies.csv`)")
            st.dataframe(
                comp_df[["gene", "allele", "population", "frequency", "source"]],
                use_container_width=True,
                hide_index=True,
            )

    render_footer()


if __name__ == "__main__":
    main()
