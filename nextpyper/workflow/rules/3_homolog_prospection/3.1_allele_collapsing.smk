pathvars:
    stage="3_homolog_prospection/30_allele_collapsing",
    results="<workdir>/<stage>",


rule allele_clustering:
    input:
        "<workdir>/2_saute/24_postprocessing/242_reheading/{sample}.fasta",
    output:
        "<results>/{sample}.fasta",
    log:
        "<logs>/<stage>/{sample}.log",
    conda:
        ENVS / "clustering.yaml"
    threads: 4
    params:
        idt=lookup("allele_clustering_idt", within=pipeline),
        others="--minseqlength 5 --qmask none --strand both",
    shell:
        """
        vsearch --threads {threads} {params.others} \
            --id {params.idt} \
            --cluster_fast {input} \
            --centroids {output} \
            2>{log}
        """
