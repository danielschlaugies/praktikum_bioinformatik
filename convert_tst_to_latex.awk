BEGIN {
    FS = "\t"
    OFS = " & "
}

NR > 1 {
    for (i = 1; i <= NF; i++) {
        printf "%s%s", $i, (i < NF ? OFS : "")
    }
    printf " \\\\\n"
}
