setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/6_clusters")


library(rpart)
library(rpart.plot)

## Model d’arbre de decisió per predir els clústers



data_sample <- readRDS("covariates_decission_tree.rds")

#data_sample_df <- as.data.frame(data_sample)

#tree_model <- rpart(Cluster_aju ~ ., data = data_sample_df, method = "class", 
#                    control = rpart.control(cp = 0.001, minsplit = 100))


# tree_model <- rpart(Cluster_aju ~ .,
#                     data = data_sample,
#                     method = "class", 
#                     control = rpart.control(minsplit = 100, 
#                                             cp = 0.005, 
#                                             xval = 0),
#                     model = TRUE)



tree_model <- rpart(Cluster_aju ~ .,
                    data = data_sample,
                    method = "class", 
                    control = rpart.control(minsplit = 100, 
                                            cp = 0.005, 
                                            xval = 10),  # Validació creuada amb 10 folds
                    model = TRUE)





saveRDS(tree_model, "2_cluster_variable_model_tree_sel_0.005_xval.rds")
