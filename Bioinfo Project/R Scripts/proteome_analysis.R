#install.packages("seqinr")
library(seqinr)
proteins <- read.fasta("Raw Data/abaumannii_ATCC19606_proteome.fasta")
length(proteins)
proteins[[1]]
protein_lengths <- sapply(proteins, length)
length(protein_lengths)
mean(protein_lengths)
max(protein_lengths)
min(protein_lengths)
hist(
  protein_lengths,
  breaks = 50,
  col= "skyblue",
  main= "Protein Length Distribution of Acinetobacter baumannii",
  xlab= "Protein Length(Amino Acids"
)
summary(protein_lengths)
quantile(protein_lengths)
sd(protein_lengths)
write.csv(
  protein_lengths,
  "Processed Data/protein_lengths.csv",
  row.names = FALSE
)
stats <- data.frame(
  Total_Proteins = length(protein_lengths),
  Mean_Length = mean(protein_lengths),
  Median_Length = median(protein_lengths),
  SD_Length = sd(protein_lengths),
  Max_Length = max(protein_lengths),
  Min_Length = min(protein_lengths)
)

write.csv(stats, "Results/proteome_statistics.csv", row.names = FALSE)
stats <- data.frame(
  Total_Proteins = length(protein_lengths),
  Mean_Length = mean(protein_lengths),
  Median_Length = median(protein_lengths),
  SD_Length = sd(protein_lengths),
  Max_Length = max(protein_lengths),
  Min_Length = min(protein_lengths)
)

write.csv(stats, "Results/proteome_statistics.csv", row.names = FALSE)
ls()
stats <- data.frame(
  Total_Proteins = length(protein_lengths),
  Mean_Length = mean(protein_lengths),
  Median_Length = median(protein_lengths),
  SD_Length = sd(protein_lengths),
  Max_Length = max(protein_lengths),
  Min_Length = min(protein_lengths)
)
stats
sum(protein_lengths > 1000)
which.max(protein_lengths)
names(proteins)[which.max(protein_lengths)]
longest_protein <- proteins[[which.max(protein_lengths)]]
length(longest_protein)
write.fasta(
  sequences = list(longest_protein),
  names="longest_protein",
  file.out= "Results/longest_protein.fasta"
)
sum(protein_lengths<150)
sum(protein_lengths>= 150& protein_lengths <=600)
sum(protein_lengths>600& protein_lengths<=1000)
sum(protein_lengths>1000)
sessionInfo()
ggsave("Figures/protein_length_distribution.png")
blast_results <- read.table(
  "E:/Bioinfo/blast_results.txt",
  sep = "\t",
  header = FALSE,
  stringsAsFactors = FALSE
)

head(blast_results)
nrow(blast_results)
human_hits <- unique(blast_results$V1)
length(human_hits)
pathogen_specific_ids <- setdiff(names(proteins), human_hits)
length(pathogen_specific_ids)
pathogen_specific_proteins <- proteins[pathogen_specific_ids]
write.fasta(
  sequences = pathogen_specific_proteins,
  names= pathogen_specific_ids,
  file.out = "Results/pathogen_specific_proteins.fasta"
)
library(seqinr)
write.fasta(
  sequences = pathogen_specific_proteins,
  names = pathogen_specific_ids,
  file.out = "Results/pathogen_specific_proteins.fasta"
)
library(seqinr)
pathogen_specific <- read.fasta(
  "Results/pathogen_specific_proteins.fasta",
  seqtype = "AA"
)
length(pathogen_specific)
ps_lengths <- sapply(pathogen_specific, length)
summary(ps_lengths)
hist(
  ps_lengths,
  breaks = 50,
  col= "lightgreen",
  main= "Length Distribution of Pathogen-Specific Proteins",
  xlab = "Protein Length (Amino Acids"
)
png("Figures/pathogen_specific_length_distribution.png", width=800, height=600)
hist(
  ps_lengths,
  breaks = 50,
  col = "lightgreen",
  main = "Length Distribution of Pathogen-Specific Proteins",
  xlab = "Protein Length (Amino Acids)"
)

dev.off()
filtered_ids <- names(ps_lengths[ps_lengths >= 100])
length(filtered_ids)
filtered_ids <- names(ps_lengths[ps_lengths >= 100])
write.fasta(
  sequences = filtered_proteins,
  names = filtered_ids,
  file.out = "Results/filtered_proteins_over100aa.fasta"
)
filtered_proteins <- pathogen_specific[filtered_ids]
library(seqinr)
write.fasta(
  sequences = filtered_proteins,
  names = filtered_ids,
  file.out = "Results/filtered_proteins_over100aa.fasta"
)
protein_names <- sapply(filtered_proteins, attr, "Annot")
head(protein_names)
essential_keywords <- c(
  "ribosomal",
  "polymerase",
  "gyrase",
  "ligase",
  "synthetase",
  "replication",
  "cell division",
  "elongation factor"
)
essential_hits <- protein_names[
  grepl(paste(essential_keywords, collapse="|"), 
        protein_names, 
        ignore.case = TRUE)
]
length(essential_hits)
head(protein_names,10)
length(protein_names)
protein_ids <- names(filtered_proteins)
gene_names <- sub(".*\\|", "", protein_ids)
gene_names <- sub("_ACIB2", "", gene_names)
head(gene_names)
length(gene_names)
membrane_patterns <- c("OMP", "porin", "membrane", "permease", "transport")
membrane_hits <- gene_names[
  grepl(paste(membrane_patterns, collapse="|"),
        gene_names,
        ignore.case = TRUE)
]
length(membrane_hits)
essential_patterns <- c(
  "dna",
  "gyrase",
  "polymerase",
  "ribosomal",
  "ligase",
  "synthetase",
  "elongation",
  "cell division",
  "mur",
  "fts"
)
essential_candidates <- protein_ids[
  grepl(paste(essential_patterns, collapse="|"),
        protein_ids,
        ignore.case = TRUE)
]
length(essential_candidates)
png("Figures/protein_length_distribution.png", width=800, height=600)
hist(
  protein_lengths,
  breaks = 50,
  col = "lightblue",
  main = "Protein Length Distribution of A. baumannii Proteome",
  xlab = "Protein Length (Amino Acids)"
)
dev.off()
ls()
candidate_ids <- names(filtered_proteins)
candidate_table <- data.frame(
  Protein_ID = candidate_ids,
  Length = ps_lengths[candidate_ids]
)
head(candidate_table)
nrow(candidate_table)
write.csv(
  candidate_table,
  "Results/candidate_drug_targets.csv",
  row.names = FALSE
)
candidate_ids <- names(filtered_proteins)

candidate_table <- data.frame(
  Protein_ID = candidate_ids,
  Length = ps_lengths[candidate_ids]
)
png("Figures/candidate_protein_lengths.png", width=800, height=600)
hist(
  candidate_table$Length,
  breaks = 50,
  col = "orange",
  main = "Candidate Drug Target Protein Lengths",
  xlab = "Protein Length (Amino Acids)"
)
dev.off()
high_priority_ids <- names(ps_lengths[ps_lengths>=400])
length(high_priority_ids)
high_priority_proteins <- filtered_proteins[high_priority_ids]
write.fasta(
  sequences = high_priority_proteins,
  names = high_priority_ids,
  file.out = "Results/high_priority_targets.fasta"
)
library(seqinr)
write.fasta(
  sequences = high_priority_proteins,
  names = high_priority_ids,
  file.out = "Results/high_priority_targets.fasta"
)
high_priority_table <- data.frame(
  Protein_ID = high_priority_ids,
  Length = ps_lengths[high_priority_ids]
)
write.csv(
  high_priority_table,
  "Results/high_priority_targets.csv",
  row.names = FALSE
)
length(high_priority_ids)
very_high_priority_ids <- names(ps_lengths[ps_lengths>=800])
length(very_high_priority_ids)
very_high_priority_proteins <- filtered_proteins[very_high_priority_ids]
write.fasta(
  sequences = very_high_priority_proteins,
  names = very_high_priority_ids,
  file.out = "Results/final_prioritized_targets.fasta"
)
final_targets_table <- data.frame(
  Protein_ID = very_high_priority_ids,
  Length = ps_lengths[very_high_priority_ids]
)
write.csv(
  final_targets_table,
  "Results/final_prioritized_targets.csv",
  row.names = FALSE
)
length(very_high_priority_ids)
install.packages("uniprotR")
install.packages("UniprotR")
library(UniprotR)
test_ids <- accessions_final[1:5] 
final_ids <- very_high_priority_ids
accessions_final <- sub(".*\\|", "", final_ids)
accessions_final <- sub("_ACIB2", "", accessions_final)
head(accessions_final)
length(accessions_final)
library(UniprotR)
test_ids <- accessions_final[1:5]
annotations_test <- GetProteinInfo(test_ids)
install.packages("httr")
install.packages("jsonlite")
library(httr)
library(jsonlite)
url <- paste0(
  "https://rest.uniprot.org/uniprotkb/",
  accessions_final[1],
  ".json"
)
response <- GET(url)
data <- fromJSON(rawToChar(response$content))
protein_names <- c()
for(id in accessions_final){
  url <- paste0("https://rest.uniprot.org/uniprotkb/", id, ".json")
  response <- GET(url)
  data <- fromJSON(rawToChar(response$content))
  
  name <- tryCatch(
    data$proteinDescription$recommendedName$fullName$value,
    error = function(e) NA
  )
  
  protein_names <- c(protein_names, name)
}
head(protein_names)
length(protein_names)
protein_names <- c()
for(id in accessions_final){
  
  url <- paste0("https://rest.uniprot.org/uniprotkb/", id, ".json")
  response <- GET(url)
  data <- fromJSON(rawToChar(response$content))
  
  name <- tryCatch(
    data$proteinDescription$recommendedName$fullName$value,
    error = function(e) {
      tryCatch(
        data$proteinDescription$submissionNames[[1]]$fullName$value,
        error = function(e) NA
      )
    }
  )
  protein_names <- c(protein_names, name)
}
length(protein_names)
head(protein_names)
writeLines(accessions_final, "Results/target_accessions.txt")
stages <- c("Initial Proteome",
            "Non-human Homologs Removed",
            "Proteins ≥100 aa",
            "Proteins ≥400 aa",
            "Final Prioritized Targets")
counts <- c(3765, 2420, 2420, 522, 75)
png("Figures/pipeline_summary.png", width=800, height=600)
plot(1:5, counts,
     type="b",
     pch=19,
     col="darkblue",
     xaxt="n",
     xlab="Filtering Steps",
     ylab="Number of Proteins",
     main="Subtractive Proteomics Pipeline")

axis(1, at=1:5, labels=stages, las=2)
dev.off()
categories <- c("Metabolism",
                "Transport",
                "Cell Envelope",
                "Replication",
                "Virulence",
                "Unknown")
counts <- c(15,14,6,7,19,6)
barplot(
  counts,
  names.arg = categories,
  col = "steelblue",
  main = "Functional Classification of Candidate Drug Targets",
  ylab = "Number of Proteins",
  las = 2
)
png("Figures/functional_classification_targets.png", width=800, height=600)
categories <- c("Metabolism",
                "Transport",
                "Cell Envelope",
                "Replication",
                "Virulence",
                "Unknown")
counts <- c(15,14,6,7,19,6)
barplot(
  counts,
  names.arg = categories,
  col = "steelblue",
  main = "Functional Classification of Candidate Drug Targets",
  ylab = "Number of Proteins",
  las = 2
)
dev.off()
