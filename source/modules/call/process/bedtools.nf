process BEDTOOLS_DEFINE_WINDOWS {

    label "BEDTOOLS"

    cpus 1
    memory 256.MB
    time 5.m

    input:
    path(ref_index)
    val(window_size)
    path(scaffold_names)

    output:
    path("genome_windows/*"), emit: windows_dir
    path("genome_windows/genome_windows.list"), emit: windows

    script:
    """
    # DIRECTORY OF GENOME WINDOW FILES
    mkdir genome_windows
    scaffold_names="\$PWD/${scaffold_names}"

    # MAKE FILE OF CHROMOSOME AND SCAFFOLD SIZES
    cut -f 1-2 ${ref_index} > genome_windows/genome_size.txt

    # MAKE CHROMOSOME AND SCAFFOLD WINDOWS
    cd genome_windows
    : > genome_windows.list
    : > scaffolds.list
    bedtools makewindows -g genome_size.txt -w ${window_size} \
    | awk -v scaffold_file="\$scaffold_names" \
        'BEGIN {
            while ((status = (getline contig < scaffold_file)) > 0) scaffolds[contig]
            if (status < 0) exit 2
        }
        { window = \$1":"\$2"-"\$3 }
        \$1 in scaffolds { print window >> "scaffolds.list"; next }
        { print window >> "genome_windows.list" }'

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
    shopt -s nullglob
    scaffold_groups=(scaffolds:*)
    if [ \${#scaffold_groups[@]} -gt 0 ]
    then
        printf '%s\\n' "\${scaffold_groups[@]}" >> genome_windows.list
    fi
    """
}
