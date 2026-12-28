rule create_pedigree_def:
    output:
        "results/sample_genotype_generation/pedigree.def"
    shell:
        r"""
cat > {output} << EOL
def pedigree 1 2
1 1
2 1 1 1sF
        """

rule get_manifest_file:
    output:
        "resources/genotype_data/manifest.csv"
    params:
        url="https://webdata.illumina.com/downloads/productfiles/global-screening-array/v2-0/gsa-24-v2-0-A1-manifest-file-csv.zip"
    shell:
        r"""
        wget {params.url} -O {output}.zip

        unzip -p {output}.zip > {output}
        """

rule parse_manifest_file:
    input:
        "resources/genotype_data/manifest.csv"
    output:
        "results/sample_genotype_generation/processed_data/manifest_parsed.csv"
    shell:
        r"""
        awk -F',' '
        BEGIN {{ start=0 }}
        
        # Turn on processing after [Assay]
        /^\[Assay\]/ {{ start=1; next }}
        
        # Skip everything before
        start==0 {{ next }}
        
        # First line after [Assay] -> header
        start==1 && NR {{
            print "CHROM","POS","A1","A2"
            start=2
            next
        }}
        
        # Process data
        start==2 {{
            chrom = $10
            pos   = $11
        
            gsub(/\[|\]/, "", $4)
            split($4, alleles, "/")
        
            a = alleles[1]
            b = alleles[2]
        
            A1 = (a < b) ? a : b
            A2 = (a < b) ? b : a
        
            print chrom, pos, A1, A2
        }}' OFS=';' {input} > {output}
        """

rule get_genomic_map:
    output:
        "resources/genotype_data/genomic_map/refined_mf_X.simmap"
    params:
        outdir="resources/genotype_data/genomic_map"
    shell:
        r"""
        wget -P {params.outdir} https://github.com/cbherer/Bherer_etal_SexualDimorphismRecombination/raw/master/Refined_genetic_map_b37.tar.gz
        tar xvzf {params.outdir}/Refined_genetic_map_b37.tar.gz -C {params.outdir}

        printf "#chr\tpos\tmale_cM\tfemale_cM\n" > {params.outdir}/refined_mf.simmap

        for chr in {{1..22}}; do
            paste {params.outdir}/Refined_genetic_map_b37/male_chr${{chr}}.txt \
                {params.outdir}/Refined_genetic_map_b37/female_chr${{chr}}.txt \
                | awk -v OFS="\t" 'NR > 1 && $2 == $6 {{print $1,$2,$4,$8}}' \
                | sed 's/^chr//' >> {params.outdir}/refined_mf.simmap
        done

        mv {params.outdir}/refined_mf.simmap {params.outdir}/refined_mf_X.simmap

        awk 'NR > 1 {{ print $1,$2,"0.0",$4 }}' \
            {params.outdir}/Refined_genetic_map_b37/female_chrX.txt \
            | sed 's/^chr//' >> {params.outdir}/refined_mf_X.simmap
        """

rule get_founder_genotypes:
    input:
        lambda wildcards:
            (
                f"resources/genotype_data/1kg_genotype_data/"
                f"ALL.chr{wildcards.chr}."
                f"{'phase3_shapeit2_mvncall_integrated_v1c' if wildcards.chr == 'X' else 'phase3_shapeit2_mvncall_integrated_v5b'}"
                f".20130502.genotypes.vcf.gz"
            )
    output:
        "results/sample_genotype_generation/processed_data/1kg_subset/1kg_HG00119_HG00120_chr{chr}.vcf.gz"
    params:
        samples="HG00119,HG00120"
    conda:
        "../envs/aneuploidy_calling.yaml"
    resources:
        runtime = 20,
        mem_mb = 8000
    shell:
        r"""
        bcftools view \
            -s {params.samples} \
            -Oz \
            -o {output} \
            {input}
        """

rule merge_founder_vcfs:
    input:
        expand(
            "results/sample_genotype_generation/processed_data/1kg_subset/1kg_HG00119_HG00120_chr{chr}.vcf.gz",
            chr=[str(i) for i in range(1, 23)] + ["X"]
        )
    output:
        "results/sample_genotype_generation/processed_data/chr1-22_X_HG00119_HG00120_genotypes.vcf.gz"
    conda:
        "../envs/aneuploidy_calling.yaml"
    resources:
        runtime = 20,
        mem_mb = 8000
    shell:
        r"""
        bcftools concat -Oz \
            -o {output} \
            {input}
        """

rule generate_sample_genotypes:
    input:
        genomic_map="resources/genotype_data/genomic_map/refined_mf_X.simmap",
        pedigree="results/sample_genotype_generation/pedigree.def",
        founders="results/sample_genotype_generation/processed_data/chr1-22_X_HG00119_HG00120_genotypes.vcf.gz"
    output:
        "results/sample_genotype_generation/ped-sim_out/chr1-22_X_HG00119_HG00120_genotypes_with_child.vcf.gz"
    params:
        out_path="results/sample_genotype_generation/ped-sim_out/chr1-22_X_HG00119_HG00120_genotypes_with_child"
    resources:
        runtime = 20,
        mem_mb = 8000
    shell:
        r"""
        software/ped-sim/ped-sim \
            -d {input.pedigree} \
            -m {input.genomic_map} \
            -i {input.founders} \
            -o {params.out_path} \
            --intf software/ped-sim/interfere/nu_p_campbell_X.tsv \
            --sexes resources/genotype_data/sample_sex.def \
            --fam \
            --bp \
            --seed 123 \
            --keep_phase
        """

rule extract_relevant_data:
    input:
        genotype="results/sample_genotype_generation/ped-sim_out/chr1-22_X_HG00119_HG00120_genotypes_with_child.vcf.gz"
    output:
        "results/sample_genotype_generation/processed_data/chr1-22_X_HG00119_HG00120_genotypes_with_child.csv"
    resources:
        runtime = 20,
        mem_mb = 8000
    conda:
        "../envs/aneuploidy_calling.yaml"
    shell:
        r"""
        sample=$(bcftools query -l {input.genotype} | paste -sd';' -)
    
        bcftools view -i 'INFO/AF>0.01&&INFO/AF<0.99' \
          {input.genotype} | \
        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\t%INFO/EUR_AF[\t%GT]\n' | \
        awk -v sample="$sample" 'BEGIN {{
            OFS=";";
            print "CHROM","POS","A1","A2","AF","EUR_AF",sample
        }}
        {{
            chrom=$1
            pos=$2
            ref=$3
            alt=$4
        
            flip = (ref > alt)
        
            if (ref < alt) {{
                A1=ref; A2=alt
            }} else {{
                A1=alt; A2=ref
            }}
        
            af     = $5
            eur_af = $6
        
            if (flip) {{
                af     = 1 - af
                eur_af = 1 - eur_af
            }}
        
            printf "%s;%s;%s;%s;%s;%s",
                   chrom, pos, A1, A2,
                   af, eur_af
        
            for (i=7; i<=NF; i++) {{
                gt = $i
        
                if (flip) {{
                    gsub("0","x",gt)
                    gsub("1","0",gt)
                    gsub("x","1",gt)
                }}
        
                printf ";%s", gt
            }}
        
            printf "\n"
        }}' > {output}
        """

rule filter_for_array_markers:
    input:
        genotypes="results/sample_genotype_generation/processed_data/chr1-22_X_HG00119_HG00120_genotypes_with_child.csv",
        markers="results/sample_genotype_generation/processed_data/manifest_parsed.csv"
    output:
        "results/sample_genotype_generation/processed_data/chr1-22_X_HG00119_HG00120_genotypes_with_child_filtered.csv"
    resources:
        runtime = 20,
        mem_mb = 8000
    shell:
        r"""
        awk -F';' 'BEGIN {{OFS=";"}}

        NR==FNR {{
        key = $1 FS $2 FS $3 FS $4
        keep[key] = 1
        next
        }}
        
        {{
        key = $1 FS $2 FS $3 FS $4
        if (key in keep) {{
            print
        }}
        }}
        ' {input.markers} \
        {input.genotypes} \
        > {output}
        """

rule extract_chr22:
    input:
        "results/sample_genotype_generation/processed_data/chr1-22_X_HG00119_HG00120_genotypes_with_child_filtered.csv"
    output:
        "results/sample_genotype_generation/processed_data/chr22_HG00119_HG00120_genotypes_with_child_filtered.csv"
    shell:
        r"""
        awk -F';' 'NR==1 || $1 == "22" {{print}}' {input} > {output}
        """
