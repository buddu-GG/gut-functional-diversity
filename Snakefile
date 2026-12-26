rule all:
    input:
        "results/figures/01_tax_vs_func_pcoa.png",
        "results/figures/02_roc_tax_vs_func.png",
        "results/tables/differential_pathways.csv"

rule fetch_data:
    output:
        "data/processed/metadata.csv",
        "data/processed/taxonomy.csv",
        "data/processed/pathways.csv"
    shell:
        "Rscript scripts/01_fetch_data.R"

rule diversity_analysis:
    input:
        "data/processed/metadata.csv",
        "data/processed/taxonomy.csv",
        "data/processed/pathways.csv"
    output:
        "results/figures/01_tax_vs_func_pcoa.png"
    shell:
        "Rscript scripts/02_diversity_analysis.R"

rule functional_ml:
    input:
        "data/processed/metadata.csv",
        "data/processed/taxonomy.csv",
        "data/processed/pathways.csv"
    output:
        "results/figures/02_roc_tax_vs_func.png",
        "results/tables/differential_pathways.csv"
    shell:
        "python scripts/03_functional_ml.py"
