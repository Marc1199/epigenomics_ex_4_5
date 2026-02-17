#!/bin/bash -ue
sed 's/ .*//' GRCh38.primary_assembly.genome.chr19.fa > genome_processed.fa
gem-indexer -i genome_processed.fa                 -o genome_index                 -T 1                 -m unlimited     && rm genome_processed.fa
