# Singe Sample  Drug Response Prediction from Differential Multi Omics Networks DrDimont
Single sample - Multi-Omics Data Analysis Pipeline
_DrDimont_LIONESS

Overview

This repository contains a single sample multi-omics data analysis pipeline that integrates protein, RNA, and phosphoprotein datasets to evaluate drug response scores. The pipeline uses correlation networks for different omics layers, applies thresholds to reduce noise, and employs LIONESS for generating sample-specific networks. The final output includes drug response scores for each sample, which can be used to predict drug efficacy.

Prerequisites

The R packages can be installed with
     install.packages("LIONESS")
     install.packages('DrDimont')


After installation, you can load the package into your session:

    library(DrDimont)
    library(LIONESS)

Installation of Python and its dependencies as a requirement 
    install_python_dependencies(package_manager="pip")

Data Preparation

The pipeline requires different omics data, eg. Protein data ,RNA data ,Phosphoprotein data 
Each dataset should have gene names as row identifiers and samples columns.

Pipeline Steps

1. Loading and Preprocessing Data
Load and preprocess the datasets to extract the numeric data, with gene names as row identifiers.
    ``` 
        data("mrna_data")
        data("protein_data")
        data("phosphosite_data")
        data("drug_gene_interactions") 

2. Identifying Group-Specific Columns
    Identify the columns corresponding to the two groups using prefixes.
    ``` 
        control <- grep("^control_", colnames(protein_matrix))
        disease <- grep("^disease_", colnames(protein_matrix)) 

3. Computing Condition-Specific Networks
    Compute condition-specific correlation networks for the control and disease groups.
    ``` 
        data_control <- cor(t(data_control[, control]))
        data_disease <- cor(t(data_disease[, disease])) 

4. Reducing Noise Using Thresholds
    Apply a threshold to reduce weak correlations and focus on the stronger relationships.
    ``` 
        threshold_value <- 0.5
        reduced_network_control <- applyThreshold(network_control, threshold_value)
        reduced_network_disease <- applyThreshold(network_disease, threshold_value) 

5. Generating Edge Lists
    Generate edge lists to identify interactions between proteins, RNA, and phosphoproteins.
    ``` 
        edge_list_control <- generateEdgeList(reduced_network_control, gene_names)
        edge_list_disease <- generateEdgeList(reduced_network_disease, gene_names) 

6. Using LIONESS for Sample-Specific Networks
LIONESS is used to generate sample-specific networks for the data.
    ``` 
        sample_specific_control <- lioness(data_control[, control], cor)
        sample_specific_disease <- lioness(data_disease[, disease], cor)

After generating the  correlation matrices for each sample using LIONESS, the next step is to integrate the DrDimont pipeline for which the layers must be created for each layer, which includes the identifiers and requires the annotations which is a required for the network generation.

7. Integrating Data and Running DrDimont
After processing all omics layers, integrate them using the DrDimont framework.
    ``` 
        # Create layers using DrDimont for each omics dataset
            mrna_layer <- make_layer(name="mrna", 
                         data_groupA=groupA_correlation_matrices$rna, 
                         data_groupB=groupB_correlation_matrices$rna,
                         identifiers_groupA=..., identifiers_groupB=...)
            protein_layer <- make_layer(name="protein", 
                            data_groupA=groupA_correlation_matrices$protein, 
                            data_groupB=groupB_correlation_matrices$protein,
                            identifiers_groupA=..., identifiers_groupB=...)
            phosphosite_layer <- make_layer(name="phosphosite", 
                                data_groupA=groupA_correlation_matrices$phospho, 
                                data_groupB=groupB_correlation_matrices$phospho,
                                identifiers_groupA=..., identifiers_groupB=...) 

8. Creating Inter-Layer Connections
The inter-layer connections was supplied by the user with make_connection(). The parameters from and to have to match to a name given in the previously created layers by make_layer(). The established connection results in an undirected combined graph. The parameter group indicates whether the connection will be applied to both groups (default) or only group A or B.
Define the inter-layer connections between the omics layers based on shared gene names.
    ``` 
        all_inter_layer_connections <- list(
        make_connection(from='mrna', to='protein', connect_on='gene_name', weight=1, group="both"),
        make_connection(from='protein', to='phosphosite', connect_on='gene_name', weight=1, group="both")) 

9. Running the Pipeline and Drug Response Analysis
Finally, evaluate the drug response scores using the generated networks.
     ``` 
        drug_target_edges <- determine_drug_targets(graphs=combined_graphs[["graphs"]], 
                                            annotations=combined_graphs[["annotations"]], 
                                            drug_target_interactions=all_drug_target_interactions, 
                                            settings=example_settings)
       
        interaction_score_graphs <- generate_interaction_score_graphs(graphs=combined_graphs[["graphs"]], 
                                                            drug_target_edgelists=drug_target_edges[["edgelists"]], 
                                                            settings=example_settings)
        
        differential_graph <- generate_differential_score_graph(interaction_score_graphs=interaction_score_graphs, 
                                                        settings=example_settings)
        
        drug_response_scores <- compute_drug_response_scores(differential_graph=differential_graph, 
                                                     drug_targets=drug_target_edges[["targets"]], 
                                                     settings=example_settings)     
                                                                                                                        
10. Final Output
The final output is a set of drug response scores for each sample, which can be analyzed further for predicting drug efficacy.
    ``` summary(drug_response_scores) ```
