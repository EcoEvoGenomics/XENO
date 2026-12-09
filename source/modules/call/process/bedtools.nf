process BEDTOOLS_DEFINE_WINDOWS {

    label "BEDTOOLS"

    cpus 1
    memory 256.MB
    time 5.m

    input:
    path(ref_index)
    val(window_size)
    val(ref_scaffold_name)

    output:
    path("genome_windows/*"), emit: windows_dir
    path("genome_windows/genome_windows.list"), emit: windows

    script:
    """
    # DIRECTORY OF GENOME WINDOW FILES
    mkdir genome_windows

    # MAKE FILE OF CHROMOSOME AND SCAFFOLD SIZES
    cut -f 1-2 ${ref_index} > genome_windows/genome_size.txt

    # MAKE CHROMOSOME WINDOWS
    cd genome_windows
    bedtools makewindows -g genome_size.txt -w ${window_size} \
    | grep -v ${ref_scaffold_name} \
    | awk '{print \$1":"\$2"-"\$3}' \
    > genome_windows.list

    # MAKE SCAFFOLD WINDOWS
    bedtools makewindows -g genome_size.txt -w ${window_size} \
    | grep ${ref_scaffold_name} \
    | awk '{print \$1":"\$2"-"\$3}' \
    > scaffolds.list

    # FIRST POSITION MUST BE 1, NOT 0
    sed -i 's/:0-/:1-/g' genome_windows.list
    sed -i 's/:0-/:1-/g' scaffolds.list

    # FOR SCAFFOLDS, MAKE TAB-DELIMITED TEMPORARY FILE
    cat scaffolds.list \
    | tr ":" "-" \
    | awk -F "-" '{print \$1"\\t",\$2"\\t",\$3}' \
    > scaffolds.tmp
    mv scaffolds.tmp scaffolds.list

    # CREATE SCAFFOLD GROUP FILES WITH NO MORE THAN window_size BASES TO GENOTYPE
    file_counter=1
    base_counter=0
    while read -r scaffold start end; do

        scaffold_window_bases=\$((end - start))

        # If adding window to current file would exceed window size, start new file
        if ((base_counter + scaffold_window_bases > ${window_size})); then
            ((file_counter++))
            base_counter=0
        fi

        output_file="scaffolds:\$(printf "%02d" "\$file_counter")"
        echo -e "\$scaffold\\t\$start\\t\$end" >> "\$output_file"

        base_counter=\$((base_counter + scaffold_window_bases))

    done < scaffolds.list

    # ADD SCAFFOLDS SUBGROUPS TO WINDOW LIST ONLY IF ANY EXIST
    n_scaffolds=\$(ls scaffolds:* | wc -l)
    if [ \${n_scaffolds} -gt 0 ]
    then
        for i in scaffolds:*; do echo \$i; done >> genome_windows.list
    fi
    """
}
