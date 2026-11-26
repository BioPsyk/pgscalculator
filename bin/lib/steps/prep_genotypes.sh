#!/bin/bash
# pgscalculator v2 - prep-genotypes step
# Extract variant IDs from genotype files and create formatted pvar files

# This script is sourced by the main pgscalculator CLI

# =============================================================================
# DEPENDENCIES CHECK
# =============================================================================

check_prep_genotypes_deps() {
    require_command "awk" "awk is required for text processing"
    require_command "sort" "sort is required for sorting variant lists"

    validate_required_config "CFG" "OUTDIR"

    # A variant list replaces the plink panel for prep. Scoring still needs genotypes.
    if [[ -n "${CFG_GENOTYPE_VARIANTS:-}" ]]; then
        require_file "${CFG_GENOTYPE_VARIANTS}" "genotype_variants file not found"
        return 0
    fi

    validate_required_config "CFG" "GENODIR" "GENOFILE"
    require_file "${CFG_GENOFILE}" "Genotype manifest file not found"
    require_dir "${CFG_GENODIR}" "Genotype directory not found"
}

# =============================================================================
# MAIN STEP FUNCTION
# =============================================================================

run_prep_genotypes() {
    log_step "Running prep-genotypes"
    
    # Check dependencies
    check_prep_genotypes_deps
    
    # Set up output directory
    local outdir="${CFG_OUTDIR}"
    local step_dir
    step_dir=$(get_step_dir "$outdir" "genotypes")
    ensure_dir "$step_dir"
    
    # Check if already completed
    if check_step_completed "$step_dir"; then
        log_info "Step already completed. Use --force to re-run."
        return 0
    fi
    
    if [[ -n "${CFG_GENOTYPE_VARIANTS:-}" ]]; then
        log_substep "Reading genotype variant list: ${CFG_GENOTYPE_VARIANTS}"
        process_variant_list "${CFG_GENOTYPE_VARIANTS}" "$step_dir" "$outdir" || return 1
    else
        log_substep "Reading genotype manifest: ${CFG_GENOFILE}"

        local genodir="${CFG_GENODIR}"
        local genofile="${CFG_GENOFILE}"
        local geno_format
        geno_format=$(detect_geno_format "$genofile")

        log_info "Detected genotype format: $geno_format"

        if [[ "$geno_format" == "plink2" ]]; then
            process_plink2_genotypes "$genofile" "$genodir" "$step_dir"
        elif [[ "$geno_format" == "plink1" ]]; then
            process_plink1_genotypes "$genofile" "$genodir" "$step_dir"
        else
            log_error "Unknown genotype format. Expected plink1 (bed/bim/fam) or plink2 (pgen/pvar/psam)"
            exit 1
        fi
    fi
    
    # Create combined sorted SNP list
    log_substep "Creating combined sorted variant list"
    create_combined_snplist "$step_dir"
    
    # Mark step as completed
    mark_step_completed "$step_dir"
    
    # Report results
    local snp_count
    snp_count=$(wc -l < "${step_dir}/snplist_sorted")
    log_info "Extracted ${snp_count} unique variants from genotypes"
    log_info "Output directory: ${step_dir}"
}

# =============================================================================
# PROCESSING FUNCTIONS
# =============================================================================

process_plink2_genotypes() {
    local genofile="$1"
    local genodir="$2"
    local step_dir="$3"
    
    log_substep "Processing PLINK2 format genotypes"
    
    for chr in $(get_chromosomes); do
        local pvar_file
        pvar_file=$(get_geno_files_for_chr "$genofile" "$genodir" "$chr" "pvar")
        
        if [[ -z "$pvar_file" ]] || [[ ! -f "$pvar_file" ]]; then
            log_warn "No pvar file found for chromosome $chr, skipping"
            continue
        fi
        
        log_debug "Processing chr${chr}: $pvar_file"
        
        # Extract and format pvar
        # Output: chr:pos, a1, a2, variant_id
        local out_pvar="${step_dir}/chr${chr}_pvar_fmt"
        
        awk -F'\t' -v OFS='\t' '
            /^#/ { next }
            {
                # PVAR format: #CHROM POS ID REF ALT ...
                chrpos = $1 ":" $2
                print chrpos, $4, $5, $3
            }
        ' "$pvar_file" > "$out_pvar"
        
        # Also extract just the variant IDs for the combined list
        awk -F'\t' '/^#/ {next} {print $3}' "$pvar_file" >> "${step_dir}/snplist_unsorted"
        
        log_debug "Wrote formatted pvar for chr${chr}"
    done
}

process_plink1_genotypes() {
    local genofile="$1"
    local genodir="$2"
    local step_dir="$3"
    
    log_substep "Processing PLINK1 format genotypes"
    
    for chr in $(get_chromosomes); do
        local bim_file
        bim_file=$(get_geno_files_for_chr "$genofile" "$genodir" "$chr" "bim")
        
        if [[ -z "$bim_file" ]] || [[ ! -f "$bim_file" ]]; then
            log_warn "No bim file found for chromosome $chr, skipping"
            continue
        fi
        
        log_debug "Processing chr${chr}: $bim_file"
        
        # Extract and format bim (similar structure to pvar)
        # BIM format: CHR, VAR_ID, CM, POS, A1, A2
        # Output: chr:pos, a1, a2, variant_id
        local out_pvar="${step_dir}/chr${chr}_pvar_fmt"
        
        awk -F'\t' -v OFS='\t' '{
            chrpos = $1 ":" $4
            print chrpos, $5, $6, $2
        }' "$bim_file" > "$out_pvar"
        
        # Also extract just the variant IDs for the combined list
        awk -F'\t' '{print $2}' "$bim_file" >> "${step_dir}/snplist_unsorted"
        
        log_debug "Wrote formatted pvar for chr${chr}"
    done
}

# genotype_variants.tsv columns: chr, pos, a1, a2, genotype_id, af, info.
# Writes the same chr{N}_pvar_fmt tables as the plink path (chr:pos, a1, a2, id)
# and prep/references/maf_computed.tsv from af (minor allele frequency).
process_variant_list() {
    local list_file="$1"
    local step_dir="$2"
    local outdir="$3"

    local prep_dir
    prep_dir=$(get_prep_dir "$outdir")
    local ref_dir="${prep_dir}/references"
    ensure_dir "$step_dir"
    ensure_dir "$ref_dir"

    local stage="${step_dir}/.variant_list_stage"
    rm -rf "$stage"
    ensure_dir "$stage"
    local allow="${stage}/chr_allow"
    get_chromosomes > "$allow"

    local snplist="${stage}/snplist_unsorted"
    local maf_output="${ref_dir}/maf_computed.tsv"
    local maf_stage="${stage}/maf_computed.tsv"
    : > "$snplist"

    if ! awk -F'\t' -v OFS='\t' -v step_dir="$stage" -v allow="$allow" -v snplist="$snplist" -v maf_out="$maf_stage" '
        BEGIN {
            while ((getline line < allow) > 0) {
                gsub(/\r/, "", line)
                if (line != "") allowed[line] = 1
            }
            close(allow)
            req["chr"] = 1; req["pos"] = 1; req["a1"] = 1; req["a2"] = 1
            req["genotype_id"] = 1; req["af"] = 1
        }
        NR == 1 {
            gsub(/\r/, "", $0)
            for (i = 1; i <= NF; i++) col[$i] = i
            missing = ""
            for (name in req) if (!(name in col)) missing = missing " " name
            if (missing != "") {
                printf "genotype_variants is missing columns:%s\n", missing > "/dev/stderr"
                header_bad = 1
                exit 2
            }
            print "GENO_ID", "MAF" > maf_out
            next
        }
        {
            gsub(/\r/, "", $0)
            if ($0 == "") next
            chr = $(col["chr"]); pos = $(col["pos"])
            a1 = toupper($(col["a1"])); a2 = toupper($(col["a2"]))
            id = $(col["genotype_id"]); af = $(col["af"])
            sub(/^chr/, "", chr)
            if (!(chr in allowed)) { skipped++; next }
            if (chr !~ /^[0-9]+$/ || pos !~ /^[0-9]+$/ || a1 == "" || a2 == "" || id == "" || af !~ /^-?[0-9]+(\.[0-9]+)?$/) {
                bad++
                next
            }
            afn = af + 0
            if (afn < 0 || afn > 1) { bad++; next }
            pvar = step_dir "/chr" chr "_pvar_fmt"
            print chr ":" pos, a1, a2, id > pvar
            print id >> snplist
            if (!(id in seen)) {
                seen[id] = 1
                maf = (afn > 0.5) ? (1 - afn) : afn
                printf "%s\t%.6f\n", id, maf > maf_out
            }
            n++
        }
        END {
            if (header_bad) exit 2
            if (bad > 0) {
                printf "genotype_variants has %d invalid rows (chr, pos, alleles, genotype_id, or af outside 0-1)\n", bad > "/dev/stderr"
                exit 2
            }
            if (n == 0) {
                printf "genotype_variants produced no variants for the requested chromosomes\n" > "/dev/stderr"
                exit 2
            }
            printf "%d\t%d\n", n + 0, skipped + 0
        }
    ' "$list_file" > "${stage}/counts"; then
        log_error "Failed to read genotype variant list: ${list_file}"
        rm -rf "$stage"
        return 1
    fi

    local n_written n_skipped
    IFS=$'\t' read -r n_written n_skipped < "${stage}/counts"

    rm -f "${step_dir}"/chr*_pvar_fmt
    local staged
    for staged in "${stage}"/chr*_pvar_fmt; do
        [[ -f "$staged" ]] || continue
        mv "$staged" "${step_dir}/"
    done
    mv "$snplist" "${step_dir}/snplist_unsorted"
    mv "$maf_stage" "$maf_output"

    local chr
    for chr in $(get_chromosomes); do
        if [[ ! -f "${step_dir}/chr${chr}_pvar_fmt" ]]; then
            : > "${step_dir}/chr${chr}_pvar_fmt"
            log_warn "No genotype-list variants for chromosome ${chr}"
        fi
    done
    rm -rf "$stage"

    log_info "Wrote ${n_written} variant-list rows (${n_skipped:-0} outside the chromosome set)"
    log_info "MAF from variant list: ${maf_output}"
}

create_combined_snplist() {
    local step_dir="$1"
    
    # Sort and deduplicate the SNP list
    LC_ALL=C sort -u "${step_dir}/snplist_unsorted" > "${step_dir}/snplist_sorted"
    
    # Clean up temp file
    rm -f "${step_dir}/snplist_unsorted"
}




