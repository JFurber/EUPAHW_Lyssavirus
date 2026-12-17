library(ape)
library(ggtree)
library(dplyr)
library(viridis)
library(phytools)


# transmission_record <- read.csv("transmission_record.csv")
transmission_record <- read.csv("transmission_record_with_flags.csv")

tree <- read.tree("tree1.nwk")

strains <- unique(transmission_record$strain_name)
strain_colors <- setNames(viridis(length(strains)), strains)

# 1. Use infectee_id because tree tips are infectees
meta <- transmission_record %>% rename(tip = infectee_id)

# 2. Keep only the last strain per individual
meta_tip <- meta %>%
  group_by(tip) %>%
  slice_tail(n = 1) %>%
  ungroup()

# 3. Convert to character
tree$tip.label <- as.character(tree$tip.label)
meta_tip$tip   <- as.character(meta_tip$tip)

# 4. Keep only tips present in the tree
meta_tip <- meta_tip %>% filter(tip %in% tree$tip.label)

# 5. Ensure tip is first column
meta_tip <- meta_tip %>% select(tip, everything())

# 6. Plot
p <- ggtree(tree) %<+% meta_tip +
  geom_tree() +
  geom_tippoint(aes(color = strain_name), size = 3) +
  geom_tiplab(size = 3, hjust = -0.5, vjust = 0.1) +
  scale_color_manual(values = strain_colors) +
  theme_tree2()

# internal node colours
# p <- p + geom_nodepoint(aes(color = strain_name), size = 3)

# internal node numbers
# p <- p + geom_text2(aes(label = node, subset = !isTip),
#                     size = 3, hjust = -0.3)

p


#%%

library(dplyr)
library(ggtree)
library(phytools)
library(phangorn)


library(phangorn)

tip_strains <- meta_tip %>% select(tip, strain_name)

node_strain <- lapply(1:max(p$data$node), function(n) {
  desc <- phangorn::Descendants(tree, n, type = "tips")[[1]]
  strains <- tip_strains$strain_name[
    match(tree$tip.label[desc], tip_strains$tip)
  ]
  strains <- strains[!is.na(strains)]
  if (length(strains) == 0) return(NA)
  names(sort(table(strains), decreasing = TRUE))[1]
})

node_df <- data.frame(
  node = 1:max(p$data$node),
  node_strain = unlist(node_strain)
)

p$data <- p$data %>%
  left_join(node_df, by = "node")


p2 <- p +
  geom_nodepoint(aes(color = node_strain), size = 3) +
  scale_color_manual(values = strain_colors, na.value = "grey70")

# internal node numbers
# p2 <- p2 + geom_text2(aes(label = node, subset = !isTip),
#                     size = 3, hjust = -0.5, vjust = 0.5)
p2


#%%%%%%%%%%% 
# Build a map from internal nodes showing infector_id




library(phangorn)

infector_map <- transmission_record %>%
  filter(infector_id != 0) %>%   # ignore founders
  select(infector_id, infectee_id)
df <- p$data

library(phangorn)

node_infector <- sapply(df$node[!df$isTip], function(n) {
  
  # descendant tips using ggtree numbering
  desc <- phangorn::Descendants(tree, n, type = "tips")[[1]]
  desc_ids <- tree$tip.label[desc]
  
  infectors <- infector_map$infector_id[
    infector_map$infectee_id %in% desc_ids
  ]
  
  if (length(infectors) == 0) return(NA)
  names(sort(table(infectors), decreasing = TRUE))[1]
})


node_df <- data.frame(
  node = df$node[!df$isTip],
  infector_id = as.numeric(node_infector)
)

p$data <- p$data %>%
  left_join(node_df, by = "node")

p <- p + geom_text2(
  aes(label = infector_id, subset = !isTip),
  hjust = -0.3, size = 3
)





