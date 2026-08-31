import qiime2.plugin
from qiime2.plugin import Plugin, Metadata, Bool, Float
from q2_types.feature_table import FeatureTable, Frequency
from q2_types.feature_data import FeatureData, Taxonomy

import q2_bugbase
from q2_bugbase._bugbase import predict_phenotypes
from q2_bugbase._visualizer import summarize_phenotypes

plugin = Plugin(
    name='bugbase',
    version=q2_bugbase.__version__,
    website='https://github.com/LaBiOmics/q2-bugbase',
    package='q2_bugbase',
    user_support_text='https://github.com/LaBiOmics/q2-bugbase/issues',
    citation_text=(
        "Ward T et al. (2017) BugBase: Predict microbiome phenotypes from 16S rRNA gene sequences. bioRxiv: 133926."
    ),
    description=(
        'QIIME 2 plugin for microbial high-level phenotype prediction (Gram staining, oxygen tolerance, '
        'biofilm formation, pathogenicity, and stress tolerance) using the BugBase framework.'
    ),
    short_description='Microbiome BugBase phenotype prediction plugin.'
)

# Register Method Action: predict-phenotypes
plugin.methods.register_function(
    function=predict_phenotypes,
    inputs={
        'table': FeatureTable[Frequency],
        'taxonomy': FeatureData[Taxonomy]
    },
    parameters={
        'normalize': Bool,
        'copy_number_normalize': Bool,
        'min_abundance': Float
    },
    outputs=[
        ('phenotype_table', FeatureTable[Frequency])
    ],
    input_descriptions={
        'table': 'ASV feature table (FeatureTable[Frequency]).',
        'taxonomy': 'Taxonomic classifications (FeatureData[Taxonomy]).'
    },
    parameter_descriptions={
        'normalize': 'Normalize phenotype abundances to relative percentages per sample (default: True).',
        'copy_number_normalize': 'Normalize ASV read counts by estimated 16S rRNA gene copy numbers before phenotype mapping (default: True).',
        'min_abundance': 'Minimum total abundance threshold to retain a phenotype (default: 0.0).'
    },
    output_descriptions={
        'phenotype_table': 'Microbial phenotype abundance feature table (FeatureTable[Frequency]).'
    },
    name='BugBase Microbial Phenotype Prediction',
    description='Predicts high-level microbial phenotypes from 16S rRNA taxonomy profiles using the BugBase framework.'
)

# Register Visualizer Action: summarize-phenotypes
plugin.visualizers.register_function(
    function=summarize_phenotypes,
    inputs={
        'table': FeatureTable[Frequency]
    },
    parameters={
        'metadata': Metadata
    },

    input_descriptions={
        'table': 'Phenotype abundance table produced by predict-phenotypes.'
    },
    parameter_descriptions={
        'metadata': 'Optional sample metadata for sample summary breakdown.'
    },
    name='BugBase Phenotype Summary Visualization',
    description='Generates an interactive HTML summary dashboard (.qzv) summarizing predicted microbial phenotypes.'
)

