import os
import pandas as pd
import biom
import qiime2

def summarize_phenotypes(
    output_dir: str,
    table: biom.Table,
    metadata: qiime2.Metadata = None
) -> None:
    """
    QIIME 2 Visualizer Action: Generates interactive Bootstrap 5 HTML summary dashboard (.qzv) for BugBase phenotypes.
    """
    # Convert biom.Table to pandas DataFrame (samples x phenotypes)
    df_pheno = pd.DataFrame(
        table.matrix_data.toarray().T,
        index=table.ids(axis='sample'),
        columns=table.ids(axis='observation')
    )

    # Compute statistics
    pheno_totals = df_pheno.mean(axis=0).sort_values(ascending=False)
    total_samples = len(df_pheno)

    # Process metadata if provided
    metadata_html = ""
    if metadata is not None:
        meta_df = metadata.to_dataframe()
        common_samples = df_pheno.index.intersection(meta_df.index)
        if len(common_samples) > 0:
            meta_sub = meta_df.loc[common_samples]
            cols_summary = []
            for col in meta_sub.columns:
                n_uniq = meta_sub[col].nunique()
                cols_summary.append(f"<span class='badge bg-secondary me-1'>{col} ({n_uniq} categories)</span>")
            
            metadata_html = f"""
            <div class="card card-custom mb-4">
                <div class="card-header bg-white py-3">
                    <h5 class="m-0 fw-bold">📋 Sample Metadata Summary</h5>
                </div>
                <div class="card-body">
                    <p class="mb-2"><strong>Matched Samples:</strong> {len(common_samples)} / {total_samples}</p>
                    <div>{''.join(cols_summary)}</div>
                </div>
            </div>
            """

    # Export TSV table inside visualization bundle
    tsv_path = os.path.join(output_dir, "bugbase_phenotype_table.tsv")
    df_pheno.to_csv(tsv_path, sep="\t")

    # Generate HTML rows for phenotype table
    pheno_rows_html = ""
    for pheno, mean_val in pheno_totals.items():
        val_fmt = round(mean_val, 2)
        pheno_clean = pheno.replace("_", " ")
        pheno_rows_html += f"""
        <tr>
            <td><strong>{pheno_clean}</strong></td>
            <td><code>{pheno}</code></td>
            <td>
                <div class="progress" style="height: 22px;">
                    <div class="progress-bar bg-primary" role="progressbar" style="width: {val_fmt}%;" aria-valuenow="{val_fmt}" aria-valuemin="0" aria-valuemax="100">{val_fmt}%</div>
                </div>
            </td>
        </tr>
        """

    # HTML Template with offline-first self-contained CSS fallback
    index_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>q2-bugbase: Microbial Phenotype Summary</title>
    <link href="https://cdn.jsdelivr.net/npm/bootstrap@5.3.0/dist/css/bootstrap.min.css" rel="stylesheet">
    <style>
        body {{ background-color: #f8f9fa; font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif; color: #212529; margin: 0; padding: 0; }}
        .container {{ max-width: 1140px; margin: 0 auto; padding: 1.5rem; }}
        .header-box {{ background: linear-gradient(135deg, #11998e 0%, #38ef7d 100%); color: white; padding: 2rem; border-radius: 12px; margin-bottom: 2rem; display: flex; justify-content: space-between; align-items: center; }}
        .header-box h1 {{ margin: 0; font-size: 2.25rem; font-weight: 700; }}
        .card-custom {{ border: 1px solid #e9ecef; border-radius: 12px; box-shadow: 0 4px 12px rgba(0,0,0,0.05); margin-bottom: 2rem; background: white; overflow: hidden; }}
        .card-header {{ background-color: #ffffff; border-bottom: 1px solid #e9ecef; padding: 1rem 1.5rem; }}
        .card-body {{ padding: 1.5rem; }}
        .btn-light {{ background-color: #ffffff; color: #11998e; border: none; padding: 0.5rem 1rem; border-radius: 6px; font-weight: bold; text-decoration: none; display: inline-block; }}
        .progress {{ background-color: #e9ecef; border-radius: 4px; overflow: hidden; height: 22px; width: 100%; display: flex; }}
        .progress-bar {{ background-color: #0d6efd; color: white; text-align: center; font-size: 0.85rem; font-weight: bold; line-height: 22px; transition: width 0.6s ease; }}
        .table {{ width: 100%; border-collapse: collapse; margin: 0; }}
        .table th, .table td {{ padding: 0.75rem 1rem; border-bottom: 1px solid #e9ecef; text-align: left; }}
        .table-light {{ background-color: #f8f9fa; }}
        .badge {{ display: inline-block; padding: 0.35em 0.65em; font-size: 0.75em; font-weight: 700; color: #fff; background-color: #6c757d; border-radius: 0.25rem; }}
    </style>
</head>
<body>
<div class="container py-4">
    <div class="header-box d-flex justify-content-between align-items-center">
        <div>
            <h1 class="display-5 fw-bold mb-1">🧫 q2-bugbase Summary Dashboard</h1>
            <p class="lead mb-0">High-Level Microbial Phenotype Predictions (Ward et al.)</p>
        </div>
        <a href="bugbase_phenotype_table.tsv" class="btn btn-light fw-bold" download>📥 Download TSV Table</a>
    </div>

    <div class="row text-center mb-4">
        <div class="col-md-6">
            <div class="card card-custom p-3">
                <h6 class="text-muted text-uppercase">Total Samples Processed</h6>
                <h2 class="fw-bold text-success">{total_samples:,}</h2>
            </div>
        </div>
        <div class="col-md-6">
            <div class="card card-custom p-3">
                <h6 class="text-muted text-uppercase">Phenotypes Predicted</h6>
                <h2 class="fw-bold text-primary">{len(df_pheno.columns)}</h2>
            </div>
        </div>
    </div>

    {metadata_html}

    <div class="card card-custom">
        <div class="card-header bg-white py-3">
            <h5 class="m-0 fw-bold">📊 Microbial Phenotype Abundances</h5>
        </div>
        <div class="card-body p-0">
            <div class="table-responsive">
                <table class="table table-hover align-middle mb-0">
                    <thead class="table-light">
                        <tr>
                            <th>Microbial Phenotype</th>
                            <th>Phenotype Key</th>
                            <th style="width: 50%;">Mean Relative Abundance (%)</th>
                        </tr>
                    </thead>
                    <tbody>
                        {pheno_rows_html}
                    </tbody>
                </table>
            </div>
        </div>
    </div>

    <div class="footer text-center text-muted py-3">
        <small>Generated with <strong>q2-bugbase</strong> | LaBiOmics / UMC Microbiome Suite</small>
    </div>
</div>
</body>
</html>
"""
    with open(os.path.join(output_dir, "index.html"), "w") as f:
        f.write(index_html)

# Alias for backward compatibility
summarize_bugbase = summarize_phenotypes

