# Project Workflow:
## Effects of Evolutionary Divergence and Model Misspecification on Phylogenetic Inference Accuracy


```R
setwd("")
```


## Scaling Trees
### Scale trees to have different levels of divergence
- tree_k0.nwk   (×1.0)
- tree_k1.nwk   (×1.5)
- tree_k2.nwk   (×2.25)
- tree_k3.nwk   (×3.375)
- tree_k4.nwk   (×5.0625)
```R
library(ape)

# read tree
tree <- read.tree("s_diverged.fasta.treefile")

# define scaling factors
k_vals <- 0:4
scales <- 1.5^k_vals

# loop and write trees
for (i in seq_along(scales)) {
  scaled_tree <- tree
  scaled_tree$edge.length <- tree$edge.length * scales[i]
  
  write.tree(scaled_tree,
             file = paste0("tree_k", k_vals[i], ".nwk"))
}
```

```Bash
mkdir -p project/{trees,simulations,trees_inferred,rf_results}
```

```Bash
mv tree_k*.nwk project/trees/
cd project
```
## Simulate Data
### Simulate sequence data sets (50 replicates) for each tree with different levels of divergence of k, for JC, K2P, and GTR
```Bash
for k in 0 1 2 3 4; do
  for model in JC K80 GTR+G; do
    for r in $(seq 1 50); do
      
      iqtree3 --alisim simulations/sim_k${k}_${model}_r${r} \
              -t trees/tree_k${k}.nwk \
              -m ${model} \
              --seqtype DNA \
              --length 1000 \
              --quiet
      
    done
  done
done
```

```Bash
cd simulations/
ls | wc -l
## 750
```

## Maximum-Likelihood Analyses using IQ-Tree (Bash terminal)
```Bash
mkdir -p trees_ml
```

```Bash
for aln in simulations/*.phy; do
  
  base=$(basename $aln .phy)

  # detect model from filename
  if [[ $base == *"JC"* ]]; then model="JC"; fi
  if [[ $base == *"K80"* ]]; then model="K80"; fi
  if [[ $base == *"GTR"* ]]; then model="GTR+G"; fi

  iqtree3 -s $aln \
          -m $model \
          -pre trees_ml/${base}_ML \
          --quiet

done
```

```Bash
ls trees_ml/*_ML.treefile | wc -l
```
## Maximum Parsimony and Neighbor Joining in R Studio
```R
setwd("")
```

```R
install.packages("ape")
install.packages("phangorn")

library(ape)
library(phangorn)
```
## NJ
```R
files <- list.files("simulations", full.names=TRUE)

dir.create("trees_nj", showWarnings=FALSE)

for (f in files) {

  aln <- read.dna(f, format="sequential")

  d <- dist.dna(aln, model="JC69")  # fixed for consistency

  tree_nj <- nj(d)

  write.tree(tree_nj,
             file=paste0("trees_nj/NJ_", basename(f), ".tre"))
}
```

```Bash
ls trees_nj | wc -l
```
For more divergent datasets the following might work better (not done in this project)
```R
for (f in files) {
    
    aln <- read.dna(f, format="sequential")
    
    d <- dist.dna(aln, model="JC69", pairwise.deletion=TRUE)
    
    if (any(!is.finite(d))) {
        cat("Skipping:", f, "\n")
        next
    }
    
    tree_nj <- nj(d)
    
    write.tree(tree_nj,
               file=paste0("trees_nj/NJ_", basename(f), ".tre"))
}
```
## MP
```R
dir.create("trees_mp", showWarnings=FALSE)

for (f in files) {

  aln <- read.dna(f, format="sequential")
  phy <- phyDat(aln, type="DNA")

  # starting tree (NJ)
  start_tree <- NJ(dist.ml(phy))

  mp_tree <- optim.parsimony(start_tree, phy)

  write.tree(mp_tree,
             file=paste0("trees_mp/MP_", basename(f), ".tre"))
}
```


```Bash
ls trees_mp | wc -l
```
## RF Distance Analysis
Compare inferred trees to true trees
```R
library(ape)
library(phangorn)

results <- data.frame()

ml_files <- list.files("trees_ml",
                       pattern="_ML\\.treefile$",
                       full.names=TRUE)

nj_files <- list.files("trees_nj",
                       pattern="^NJ_.*\\.tre$",
                       full.names=TRUE)

mp_files <- list.files("trees_mp",
                       pattern="^MP_.*\\.tre$",
                       full.names=TRUE)

all_files <- c(ml_files, nj_files, mp_files)

for (f in all_files) {

  name <- basename(f)

  k_match <- regmatches(name, regexpr("sim_k[0-9]+", name)) # extracting k
  k <- as.numeric(gsub("sim_k", "", k_match))

  if (is.na(k)) next

  model <- sub(".*sim_k[0-9]+_([A-Z0-9\\+]+)_.*", "\\1", name) # extracting model

  method <- if (grepl("^NJ_", name)) { # detecting method
              "NJ"
            } else if (grepl("^MP_", name)) {
              "MP"
            } else if (grepl("_ML\\.treefile$", name)) {
              "ML"
            } else {
              next
            }

  inferred <- read.tree(f) # reading the inferred tree


  true_file <- paste0("trees/tree_k", k, ".nwk") # true tree for comparison
  if (!file.exists(true_file)) next

  true <- read.tree(true_file)


  rf <- RF.dist(inferred, true) # RF distance


  results <- rbind(results, # store result
                   data.frame(k = k,
                              model = model,
                              method = method,
                              RF = rf))
}

write.csv(results, "rf_results.csv", row.names = FALSE)
```
## Plot Results
```R
library(ggplot2)

# Order models (panels)
results$model <- factor(results$model,
                        levels = c("JC", "K80", "GTR+G"))

# Order methods (legend)
results$method <- factor(results$method,
                         levels = c("ML", "NJ", "MP"))

ggplot(results, aes(x = k, y = RF, color = method)) +

  # mean lines
  stat_summary(aes(group = method),
               fun = mean,
               geom = "line",
               linewidth = 1.2) +

  # mean points
  stat_summary(aes(group = method),
               fun = mean,
               geom = "point",
               size = 2) +

  # facet by TRUE model
  facet_wrap(~model, nrow = 1) +

  # divergence labels
  scale_x_continuous(
    breaks = 0:4,
    labels = round(1.5^(0:4), 2)
  ) +

  # labels
  labs(
    x = "Evolutionary divergence (1.5^k)",
    y = "Mean RF distance",
    color = "Method",
    title = "Effect of inference method and substitution model on phylogenetic accuracy"
  ) +

  # theme
  theme_classic()
```
## Performing ML Mismatch Analyses
```Bash
mkdir -p trees_ml_mismatch
```

```Bash
for aln in simulations/*.phy; do

  base=$(basename $aln .phy)

  for model in JC K80 GTR+G; do

    iqtree3 -s $aln \
            -m $model \
            --seqtype DNA \
            -pre trees_ml_mismatch/${base}_ML_${model} \
            --quiet

  done

done
```
```Bash
ls trees_ml_mismatch/*.treefile | wc -l
```

## Mismatch RF Distance Analysis
```R
library(ape)
library(phangorn)
```
```R
results <- data.frame()

ml_files <- list.files("trees_ml_mismatch",
                       pattern="\\.treefile$",
                       full.names=TRUE)

for (f in ml_files) {

  name <- basename(f)

  k <- as.numeric(sub(".*sim_k([0-9]+)_.*", "\\1", name)) # extract k
  if (is.na(k)) next

  true_model <- sub(".*sim_k[0-9]+_([A-Z0-9\\+]+)_.*", "\\1", name) # true simulation model

  inf_model <- sub(".*_ML_([A-Z0-9\\+]+)\\.treefile$", "\\1", name) # inference model

  inferred <- read.tree(f) # read trees

  true_file <- paste0("trees/tree_k", k, ".nwk")
  if (!file.exists(true_file)) next

  true <- read.tree(true_file)

  rf <- RF.dist(inferred, true) # RF distance

  results <- rbind(results, # store results
                   data.frame(k = k,
                              true_model = true_model,
                              inf_model = inf_model,
                              RF = rf))
}

write.csv(results, "rf_mismatch_results.csv", row.names=FALSE)
```
### Check values - Sanity Check
```Bash
table(results$true_model)
table(results$inf_model)
table(results$k)
```
```Bash
table(results$true_model, results$inf_model)
```
## Plot Mismatch Results
```R
library(ggplot2)

# create divergence
results$divergence <- 1.5^results$k

# ordering
results$true_model <- factor(results$true_model,
                             levels = c("JC", "K80", "GTR+G"))

results$inf_model <- factor(results$inf_model,
                            levels = c("JC", "K80", "GTR+G"))


ggplot(results, aes(x = divergence, y = RF, color = inf_model)) +

  # raw data
  geom_point(alpha = 0.1) +

  # mean lines
  stat_summary(aes(group = inf_model),
               fun = mean,
               geom = "line",
               linewidth = 1) +

  # mean points
  stat_summary(aes(group = inf_model),
               fun = mean,
               geom = "point",
               size = 2) +

  # facet by TRUE model
  facet_wrap(~true_model) +

  # log scale
  scale_x_log10() +

  # labels
  labs(
    x = "Evolutionary divergence (1.5^k)",
    y = "Mean RF distance",
    color = "Inference model",
    title = "Effect of model misspecification on phylogenetic accuracy"
  )
```