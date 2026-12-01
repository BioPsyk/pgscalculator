#!/bin/bash
# pgscalculator v2 - calc-posteriors step
# Calculate posterior effects using sbayesR

# This script is sourced by the main pgscalculator CLI

# =============================================================================
# DEPENDENCIES CHECK
# =============================================================================

check_calc_posteriors_deps() {
    require_command "gctb" "gctb (sbayesR) is required for posterior calculation"
    require_command "awk" "awk is required for text processing"
    
    # Check config variables
    validate_required_config "CFG" "OUTDIR" "LDDIR"
    
    # Check LD reference directory
    require_dir "${CFG_LDDIR}" "LD reference directory not found"
}

# =============================================================================
# MAIN STEP FUNCTION
# =============================================================================

# Stop sBayesR before GCTB when the filtered sumstat's allelic SDs disagree
# with the LD-reference frequency on at least 20% of variants. The fraction
# is written to details/allelic_sd_sbayesr.log either way.
gate_allelic_sd() {
    local method="$1"
    local filtered_dir="$2"
    local sumstat_dir="$3"
    local r_script="${SCRIPT_DIR}/lib/scripts/allelic_sd.R"
    local sd_log="${sumstat_dir}/details/allelic_sd_${method}.log"
    local trait_type=""
    local metadata_file=""
    local rc=0
    local found=0
    local f

    for f in "${filtered_dir}"/chr*_filtered.tsv; do
        [[ -f "$f" ]] || continue
        found=1
        break
    done
    if [[ $found -eq 0 ]]; then
        return 0
    fi

    require_command "Rscript" "Rscript is required for the allelic SD check"
    require_file "$r_script" "Bundled helper bin/lib/scripts/allelic_sd.R not found"

    [[ -n "${CFG_INPUT:-}" ]] && metadata_file="${CFG_INPUT}/cleaned_metadata.yaml"
    if [[ -n "$metadata_file" && -f "$metadata_file" ]]; then
        trait_type=$(awk -F': ' '$1=="stats_TraitType"{gsub(/^[ \t]+|[ \t]+$/, "", $2); print $2; exit}' "$metadata_file")
    fi

    local -a cmd=(
        Rscript "$r_script"
        --filtered-dir "$filtered_dir"
        --method "$method"
        --log "$sd_log"
    )
    if [[ -n "$trait_type" ]]; then
        cmd+=(--trait-type "$trait_type")
    fi

    "${cmd[@]}" || rc=$?
    if [[ $rc -eq 2 ]]; then
        log_error "Allelic SD check stopped sBayesR. See ${sd_log}"
        return 1
    fi
    if [[ $rc -ne 0 ]]; then
        log_error "Allelic SD check failed (exit ${rc})"
        return 1
    fi
    return 0
}

run_calc_posteriors() {
    local sumstat_name="$1"
    local specific_chr="${2:-}"  # Optional: run only specific chromosome
    
    log_step "Running calc-posteriors for: $sumstat_name"
    
    # Check dependencies
    check_calc_posteriors_deps
    
    # Set up directories
    local outdir="${CFG_OUTDIR}"
    local sumstat_dir
    sumstat_dir=$(get_sumstat_dir "$outdir" "$sumstat_name")
    migrate_sumstat_step_dir "$sumstat_dir" "$(method_filtered_dir_name sbayesr)"
    migrate_sumstat_step_dir "$sumstat_dir" "posteriors"
    local filter_dir
    filter_dir=$(get_method_filtered_dir "$sumstat_dir" "sbayesr")
    local step_dir
    step_dir=$(get_sumstat_step_dir "$sumstat_dir" "posteriors")
    ensure_dir "$step_dir"
    
    # Check that filter-variants has been run
    require_dir "$filter_dir" "Run 'pgscalculator filter-variants' first"

    # Auto-detect single-chromosome runs from config (important for --sbatch-array mode where config is rewritten).
    # `run_pipeline.sh` calls this step with specific_chr="", so we must infer it here.
    if [[ -z "$specific_chr" ]] && [[ -n "${CFG_CHROMOSOMES:-}" ]] && [[ "${CFG_CHROMOSOMES}" =~ ^(chr)?[0-9]+$ ]]; then
        specific_chr="${CFG_CHROMOSOMES#chr}"
    fi

    # Check if already completed (only if not running specific chr)
    if [[ -z "$specific_chr" ]] && check_step_completed "$step_dir"; then
        log_info "Step already completed. Use --force to re-run."
        return 0
    fi

    # Same allelic-SD stop as LDpred2, on this method's filtered sumstat.
    # Under 20% the fraction is only recorded in details/.
    if [[ "${DRY_RUN:-0}" -ne 1 ]]; then
        gate_allelic_sd "sbayesr" "$filter_dir" "$sumstat_dir" || return 1
    fi

    invalidate_posterior_dependent_outputs "$sumstat_dir" "sbayesr"
    
    local lddir="${CFG_LDDIR}"
    local mapfile="${CFG_MAPFILE:-${SCRIPT_DIR}/../assets/sumstats_column_names_map.tsv}"
    
    # Get sbayesR options from config
    local sbayesr_options
    sbayesr_options=$(build_sbayesr_options)
    
    log_info "sbayesR options: $sbayesr_options"
    
    # Determine which chromosomes to process
    local chromosomes
    if [[ -n "$specific_chr" ]]; then
        chromosomes="$specific_chr"
    else
        chromosomes=$(get_chromosomes)
    fi
    
    # Process each chromosome
    local success_count=0
    local fail_count=0
    
    for chr in $chromosomes; do
        local chr_filtered="${filter_dir}/chr${chr}_filtered.tsv"
        
        if [[ ! -f "$chr_filtered" ]]; then
            log_warn "chr${chr}: missing filtered sumstat: ${chr_filtered} (writing empty posteriors and continuing)"
            ((fail_count++))
            mkdir -p "${step_dir}/work_chr${chr}" 2>/dev/null || true
            echo "filtered_sumstat_missing" > "${step_dir}/work_chr${chr}/FAILED"
            echo "SNP A1 A2 b se pval Freq N effect pj" > "${step_dir}/chr${chr}.snpRes"
            continue
        fi
        
        # Check if chr already processed. --force recomputes named posteriors.
        if [[ -f "${step_dir}/chr${chr}.snpRes" ]] && [[ "${FORCE:-0}" -ne 1 ]]; then
            log_debug "chr${chr} already processed, skipping"
            ((success_count++))
            continue
        fi
        if [[ "${FORCE:-0}" -eq 1 ]]; then
            rm -f "${step_dir}/chr${chr}.snpRes"
            rm -rf "${step_dir}/work_chr${chr}"
        fi
        
        log_substep "Processing chromosome ${chr}"
        
        if process_chr_posteriors "$chr" "$chr_filtered" "$lddir" "$step_dir" "$mapfile" "$sbayesr_options"; then
            ((success_count++))
        else
            ((fail_count++))
            log_warn "chr${chr} posterior calculation failed"
        fi
    done
    
    # Mark completion even if some chromosomes failed; failures are tracked via:
    # - ${step_dir}/work_chr*/FAILED markers
    # - empty chr*.snpRes placeholders
    if [[ $fail_count -gt 0 ]]; then
        log_warn "calc-posteriors had issues for ${fail_count} chromosome(s) (placeholders written; see ${step_dir}/work_chr*/FAILED)"
    fi

    if [[ -z "$specific_chr" ]]; then
        mark_step_completed "$step_dir"
    else
        date '+%Y-%m-%d %H:%M:%S' > "${step_dir}/.completed_chr${specific_chr}"
        log_debug "Marked chr${specific_chr} as completed: ${step_dir}/.completed_chr${specific_chr}"
    fi
    
    log_info "Completed: ${success_count} chromosomes, Failed: ${fail_count}"
    log_info "Output directory: ${step_dir}"
}

# =============================================================================
# PROCESSING FUNCTIONS
# =============================================================================

process_chr_posteriors() {
    local chr="$1"
    local chr_filtered="$2"
    local lddir="$3"
    local step_dir="$4"
    local mapfile="$5"
    local sbayesr_options="$6"
    
    local chr_workdir="${step_dir}/work_chr${chr}"
    mkdir -p "$chr_workdir"
    local failed_marker="${chr_workdir}/FAILED"
    
    # Step 1: Format sumstat for sbayesR
    local sbayesr_input="${chr_workdir}/chr${chr}_sbayesr.ma"
    if ! format_for_sbayesr "$chr_filtered" "$sbayesr_input" "$mapfile"; then
        log_warn "chr${chr}: failed to generate sbayesR input (.ma); writing empty posteriors and continuing."
        echo "format_for_sbayesr_failed" > "$failed_marker"
        # Empty output placeholder (keeps downstream steps runnable)
        echo "SNP A1 A2 b se pval Freq N effect pj" > "${step_dir}/chr${chr}.snpRes"
        return 0
    fi

    if [[ ! -f "$sbayesr_input" ]]; then
        log_warn "chr${chr}: sbayesR input file missing after generation; writing empty posteriors and continuing."
        echo "ma_missing" > "$failed_marker"
        echo "SNP A1 A2 b se pval Freq N effect pj" > "${step_dir}/chr${chr}.snpRes"
        return 0
    fi
    
    # Check we have variants
    local variant_count
    variant_count=$(wc -l < "$sbayesr_input")
    variant_count=$((variant_count - 1))
    
    if [[ $variant_count -lt 10 ]]; then
        log_warn "chr${chr}: Only ${variant_count} variants, skipping"
        # Create empty output
        echo "SNP A1 A2 b se pval Freq N effect pj" > "${step_dir}/chr${chr}.snpRes"
        return 0
    fi
    
    log_debug "chr${chr}: ${variant_count} variants for sbayesR"
    
    # Step 2: Find LD reference files
    local ld_bin
    local ld_info
    ld_bin=$(find_ld_file "$lddir" "$chr" "bin")
    ld_info=$(find_ld_file "$lddir" "$chr" "info")
    
    if [[ -z "$ld_bin" ]] || [[ -z "$ld_info" ]]; then
        log_warn "chr${chr}: Could not find LD reference files; writing empty posteriors and continuing."
        echo "ldref_missing" > "$failed_marker"
        echo "SNP A1 A2 b se pval Freq N effect pj" > "${step_dir}/chr${chr}.snpRes"
        return 0
    fi
    
    # Get LD prefix (remove .bin extension)
    local ld_prefix="${ld_bin%.bin}"
    
    log_debug "LD reference: $ld_prefix"
    
    # Step 3: Run sbayesR
    local out_prefix="${chr_workdir}/chr${chr}"
    
    # Build command
    local cmd="gctb --sbayes R"
    cmd+=" --gwas-summary ${sbayesr_input}"
    cmd+=" --ldm ${ld_prefix}"
    cmd+=" --out ${out_prefix}"
    cmd+=" ${sbayesr_options}"
    
    log_debug "Running: $cmd"
    
    if [[ "${DRY_RUN}" -eq 1 ]]; then
        log_info "DRY RUN: Would execute: $cmd"
        return 0
    fi
    
    # Execute sbayesR
    if eval "$cmd" > "${chr_workdir}/sbayesr.log" 2>&1; then
        # Move output to final location
        if [[ -f "${out_prefix}.snpRes" ]]; then
            mv "${out_prefix}.snpRes" "${step_dir}/chr${chr}.snpRes"
            log_debug "chr${chr}: sbayesR completed successfully"
            return 0
        else
            log_warn "chr${chr}: sbayesR did not produce output; writing empty posteriors and continuing."
            echo "sbayesr_no_output" > "$failed_marker"
            echo "SNP A1 A2 b se pval Freq N effect pj" > "${step_dir}/chr${chr}.snpRes"
            return 0
        fi
    else
        log_warn "chr${chr}: sbayesR failed; writing empty posteriors and continuing. Check ${chr_workdir}/sbayesr.log"
        echo "sbayesr_failed" > "$failed_marker"
        echo "SNP A1 A2 b se pval Freq N effect pj" > "${step_dir}/chr${chr}.snpRes"
        return 0
    fi
}

format_for_sbayesr() {
    local input_file="$1"
    local output_file="$2"
    local mapfile="$3"
    
    # sbayesR .ma format: SNP A1 A2 freq b se p N
    # Use the mapfile to determine column mapping
    
    # Get header from input
    local header
    header=$(head -1 "$input_file")

    # Detect delimiter (we expect TSV, but be defensive)
    local fs
    if echo "$header" | grep -q $'\t'; then
        fs=$'\t'
    else
        fs='[ \t]+'
    fi

    # Find column indices (pick a single best match, deterministically)
    local snp_col a1_col a2_col freq_col beta_col se_col p_col n_col

    # Prefer LDREF_SNPID, then RSID, then SNP/ID
    snp_col=$(echo "$header" | awk -F"$fs" '
        { for(i=1;i<=NF;i++) if($i=="LDREF_SNPID") {print i; exit} }
        { for(i=1;i<=NF;i++) if($i=="RSID"||$i=="rsid") {print i; exit} }
        { for(i=1;i<=NF;i++) if($i=="SNP"||$i=="ID") {print i; exit} }
    ')
    a1_col=$(echo "$header" | awk -F"$fs" '{for(i=1;i<=NF;i++) if($i=="A1"||$i=="EffectAllele"||$i=="effect_allele") {print i; exit}}')
    a2_col=$(echo "$header" | awk -F"$fs" '{for(i=1;i<=NF;i++) if($i=="A2"||$i=="OtherAllele"||$i=="other_allele") {print i; exit}}')
    # Own EAF first. Never EAF_1KG: that column is 1000 Genomes frequency and
    # is dropped in format-sumstat. A first-match scan would still pick it when
    # it sits to the left of the EAF column filter-variants fills from the LD reference.
    freq_col=$(echo "$header" | awk -F"$fs" '
        function findcol(name,    i) {
            for (i=1; i<=NF; i++) if ($i==name) return i
            return 0
        }
        {
            c = findcol("EAF")
            if (!c) c = findcol("Freq")
            if (!c) c = findcol("freq")
            if (c) print c
        }
    ')
    beta_col=$(echo "$header" | awk -F"$fs" '{for(i=1;i<=NF;i++) if($i=="B"||$i=="BETA"||$i=="beta") {print i; exit}}')
    se_col=$(echo "$header" | awk -F"$fs" '{for(i=1;i<=NF;i++) if($i=="SE"||$i=="se") {print i; exit}}')
    p_col=$(echo "$header" | awk -F"$fs" '{for(i=1;i<=NF;i++) if($i=="P"||$i=="p"||$i=="pval") {print i; exit}}')
    # Column N only. filter-variants (add_sample_size) already copied Neff,
    # the case/control formula, or the metadata scalar into N. A left-to-right
    # scan of N/n/Neff would ignore that choice when Neff sits further left.
    n_col=$(echo "$header" | awk -F"$fs" '
        function findcol(name,    i) {
            for (i = 1; i <= NF; i++) if ($i == name) return i
            return 0
        }
        {
            c = findcol("N")
            if (c) print c
        }
    ')

    log_debug "Column indices: SNP=$snp_col A1=$a1_col A2=$a2_col FREQ=$freq_col BETA=$beta_col SE=$se_col P=$p_col N=$n_col"

    # Fail fast if required columns are missing (prevents malformed .ma and GCTB segfaults)
    local missing_cols=""
    [[ -z "$snp_col" ]] && missing_cols="${missing_cols} SNP/RSID"
    [[ -z "$a1_col" ]] && missing_cols="${missing_cols} A1"
    [[ -z "$a2_col" ]] && missing_cols="${missing_cols} A2"
    [[ -z "$freq_col" ]] && missing_cols="${missing_cols} EAF/Freq"
    [[ -z "$beta_col" ]] && missing_cols="${missing_cols} B"
    [[ -z "$se_col" ]] && missing_cols="${missing_cols} SE"
    [[ -z "$p_col" ]] && missing_cols="${missing_cols} P"
    [[ -z "$n_col" ]] && missing_cols="${missing_cols} N"
    if [[ -n "$missing_cols" ]]; then
        log_error "format_for_sbayesr: missing required columns:${missing_cols}"
        log_error "Header was: $header"
        return 1
    fi

    # Format for sbayesR (space-separated)
    # IMPORTANT: GCTB expects the sample-size column header to be "N" (uppercase).
    # If we emit "n", GCTB may ignore it and (with --impute-n) derive a per-SNP N,
    # triggering its internal N-outlier filter and dropping large numbers of SNPs.
    echo "SNP A1 A2 freq b se p N" > "$output_file"

    # Build .ma and drop obviously bad rows.
    # NOTE: keep this awk POSIX-compatible (avoid /regex/i flags).
    #
    # We also trim leading/trailing whitespace/CR from fields before validating.
    # This prevents subtle cases where "NA " / "0.123\r" bypass checks and can
    # yield malformed output rows (NF != 8) when printed with whitespace FS.
    awk -F"$fs" -v OFS=' ' \
        -v snp="$snp_col" -v a1="$a1_col" -v a2="$a2_col" \
        -v freq="$freq_col" -v beta="$beta_col" -v se="$se_col" \
        -v p="$p_col" -v n="$n_col" '
        function trim(x) { gsub(/^[ \t\r]+|[ \t\r]+$/, "", x); return x }
        function is_na(x, lx) {
            x=trim(x); lx=tolower(x);
            return (x=="" || lx=="na" || lx=="nan")
        }
        function has_nan_inf(x, lx) { lx=tolower(trim(x)); return (index(lx,"nan") || index(lx,"inf")) }
        function is_num(x) { return (x ~ /^[+-]?([0-9]*\.[0-9]+|[0-9]+)([eE][+-]?[0-9]+)?$/) }
        NR == 1 { next }
        {
            total++

            snp_v = trim($snp)
            a1_v = trim($a1)
            a2_v = trim($a2)
            freq_v = trim($freq)
            beta_v = trim($beta)
            se_v = trim($se)
            p_v = trim($p)
            n_v = trim($n)

            # Guard against missing/NA fields
            if (is_na(snp_v) || is_na(a1_v) || is_na(a2_v) || is_na(freq_v) || is_na(beta_v) || is_na(se_v) || is_na(p_v) || is_na(n_v)) {
                dropped_na++
                next
            }

            # Avoid inf/nan strings
            if (has_nan_inf(freq_v) || has_nan_inf(beta_v) || has_nan_inf(se_v) || has_nan_inf(p_v) || has_nan_inf(n_v)) { dropped_naninf++; next }

            # Numeric sanity
            if (!is_num(freq_v) || !is_num(beta_v) || !is_num(se_v) || !is_num(p_v) || !is_num(n_v)) { dropped_nonnum++; next }

            # Range sanity
            if (freq_v+0 <= 0 || freq_v+0 >= 1) { dropped_range++; next }
            if (se_v+0 <= 0) { dropped_range++; next }
            if (p_v+0 < 0 || p_v+0 > 1) { dropped_range++; next }
            if (n_v+0 <= 0) { dropped_range++; next }

            print snp_v, a1_v, a2_v, freq_v, beta_v, se_v, p_v, n_v
            kept++
        }
        END {
            # Print a one-line summary to stderr (helps debug "header-only" output)
            if (kept+0 == 0) {
                print "format_for_sbayesr: 0 variants kept (total=" total+0 \
                      ", dropped_na=" dropped_na+0 \
                      ", dropped_naninf=" dropped_naninf+0 \
                      ", dropped_nonnum=" dropped_nonnum+0 \
                      ", dropped_range=" dropped_range+0 ")" > "/dev/stderr"
            }
        }
    ' "$input_file" >> "$output_file"

    # Validate: every data row must have exactly 8 fields
    local bad_lines
    bad_lines=$(awk 'NR>1 && NF!=8 {c++} END{print c+0}' "$output_file")
    if [[ "$bad_lines" -gt 0 ]]; then
        log_error "format_for_sbayesr: generated malformed .ma (${bad_lines} data lines did not have 8 columns): $output_file"
        log_error "Example bad lines:"
        # Print the first few bad lines anywhere in the file (not just early rows)
        awk 'NR>1 && NF!=8 {print "  " $0; n++; if(n>=5) exit}' "$output_file" >&2
        return 1
    fi

    return 0
}

find_ld_file() {
    local lddir="$1"
    local chr="$2"
    local ext="$3"  # bin or info
    
    # Try different naming patterns
    local patterns=(
        "${lddir}/band_chr${chr}.ldm.sparse.${ext}"
        "${lddir}/*chr${chr}.ldm.sparse.${ext}"
        "${lddir}/*_chr${chr}.${ext}"
        "${lddir}/*_${chr}.${ext}"
    )
    
    for pattern in "${patterns[@]}"; do
        local matches
        matches=$(ls $pattern 2>/dev/null | head -1)
        if [[ -n "$matches" ]] && [[ -f "$matches" ]]; then
            echo "$matches"
            return 0
        fi
    done
    
    # Broader search
    local found
    found=$(find "$lddir" -name "*chr${chr}*.${ext}" -type f 2>/dev/null | head -1)
    if [[ -n "$found" ]]; then
        echo "$found"
        return 0
    fi
    
    echo ""
    return 1
}




