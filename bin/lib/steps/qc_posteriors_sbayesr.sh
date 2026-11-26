#!/bin/bash
# pgscalculator v2 - post-posterior QC
# Flag mapped posteriors with |Effect| > factor * |B| and write a cleaned
# posterior set for a second scoring branch. Original mapped posteriors are
# never modified. The same rule is used for sBayesR and LDpred2.
#
# Opt-in via <method>.posterior_qc.enabled (default false), or the product
# flags --sbayesr-qc / --ldpred2-qc.

check_qc_posteriors_deps() {
    require_command "awk" "awk is required for posterior QC"
    validate_required_config "CFG" "OUTDIR"
}

check_qc_posteriors_sbayesr_deps() {
    check_qc_posteriors_deps
}

run_qc_posteriors_sbayesr() {
    run_qc_posteriors "$1" "${2:-}" "sbayesr"
}

run_qc_posteriors_ldpred2() {
    run_qc_posteriors "$1" "${2:-}" "ldpred2"
}

run_qc_posteriors() {
    local sumstat_name="$1"
    local specific_chr="${2:-}"
    local method="${3:-sbayesr}"

    case "$method" in
        sbayesr|ldpred2) ;;
        *)
            log_error "Invalid posterior QC method: '${method}' (expected: sbayesr|ldpred2)"
            return 1
            ;;
    esac

    log_step "Running qc-posteriors-${method} for: $sumstat_name"

    check_qc_posteriors_deps

    if ! posterior_qc_enabled "$method"; then
        log_info "${method}.posterior_qc.enabled is false; skipping qc-posteriors-${method}"
        return 0
    fi

    local outdir="${CFG_OUTDIR}"
    local sumstat_dir
    sumstat_dir=$(get_sumstat_dir "$outdir" "$sumstat_name")
    migrate_sumstat_all_step_dirs "$sumstat_dir"

    local mapped_dir qcd_dir qc_dir filtered_dir
    mapped_dir=$(get_method_posteriors_mapped_dir "$sumstat_dir" "$method")
    qcd_dir=$(get_sumstat_step_dir "$sumstat_dir" "posteriors_mapped_${method}_qcd")
    qc_dir=$(get_sumstat_step_dir "$sumstat_dir" "posteriors_qc_${method}")
    filtered_dir=$(get_method_filtered_dir "$sumstat_dir" "$method")
    ensure_dir "$qcd_dir"
    ensure_dir "$qc_dir"

    require_dir "$mapped_dir" "Run 'pgscalculator format-posteriors --method ${method}' first"
    require_dir "$filtered_dir" "Run 'pgscalculator filter-variants --method ${method}' first"

    if [[ -z "$specific_chr" ]] && [[ -n "${CFG_CHROMOSOMES:-}" ]] && [[ "${CFG_CHROMOSOMES}" =~ ^(chr)?[0-9]+$ ]]; then
        specific_chr="${CFG_CHROMOSOMES#chr}"
    fi

    if [[ -z "$specific_chr" ]] && check_step_completed "$qc_dir"; then
        if ls "${qcd_dir}"/chr*.snpRes >/dev/null 2>&1; then
            log_info "Step already completed. Use --force to re-run."
            return 0
        fi
        log_warn "Found ${qc_dir}/.completed but no QC'd snpRes outputs; re-running."
    fi

    local factor
    factor=$(posterior_qc_factor "$method")
    log_info "Posterior QC rule: abs(Effect) > ${factor} * abs(B)"

    local chromosomes
    if [[ -n "$specific_chr" ]]; then
        chromosomes="$specific_chr"
    else
        chromosomes=$(get_chromosomes)
    fi

    local total_in=0 total_flagged=0 total_kept=0 fail_count=0
    local chr
    for chr in $chromosomes; do
        local mapped_file="${mapped_dir}/chr${chr}.snpRes"
        local matched_file="${filtered_dir}/chr${chr}_matched.tsv"
        local qcd_file="${qcd_dir}/chr${chr}.snpRes"
        local qc_table="${qc_dir}/chr${chr}_qc.tsv"
        local marker="${qc_dir}/.completed_chr${chr}"

        if [[ -n "$specific_chr" ]] && [[ -f "$marker" ]] && [[ "${FORCE:-0}" -ne 1 ]]; then
            log_info "qc-posteriors-${method} chr${chr} already completed. Use --force to re-run."
            continue
        fi

        if [[ ! -f "$mapped_file" ]]; then
            log_warn "chr${chr}: missing mapped posteriors ${mapped_file}"
            echo -e "ID\tA1\tA2\tFreq\tEffect\tSE\tPIP" > "$qcd_file"
            echo -e "ID\tB\tEffect\tflagged\tfive_x_abs_B\tabs_ratio" > "$qc_table"
            echo "mapped_missing" > "${qc_dir}/FAILED_chr${chr}"
            fail_count=$((fail_count + 1))
            continue
        fi
        if [[ ! -f "$matched_file" ]]; then
            log_warn "chr${chr}: missing matched sumstat ${matched_file}"
            echo -e "ID\tA1\tA2\tFreq\tEffect\tSE\tPIP" > "$qcd_file"
            echo -e "ID\tB\tEffect\tflagged\tfive_x_abs_B\tabs_ratio" > "$qc_table"
            echo "matched_missing" > "${qc_dir}/FAILED_chr${chr}"
            fail_count=$((fail_count + 1))
            continue
        fi

        local counts
        counts=$(qc_posteriors_chr "$chr" "$mapped_file" "$matched_file" "$qcd_file" "$qc_table" "$factor")
        local n_in n_flag n_keep
        n_in=$(echo "$counts" | awk '{print $1}')
        n_flag=$(echo "$counts" | awk '{print $2}')
        n_keep=$(echo "$counts" | awk '{print $3}')
        total_in=$((total_in + n_in))
        total_flagged=$((total_flagged + n_flag))
        total_kept=$((total_kept + n_keep))
        log_debug "chr${chr}: in=${n_in} flagged=${n_flag} kept=${n_keep}"

        if [[ -n "$specific_chr" ]]; then
            date '+%Y-%m-%d %H:%M:%S' > "$marker"
        fi
    done

    # Always refresh summary from all per-chr QC tables present (works for
    # chromosomes: 22 configs and for SLURM array tasks that finish out of order).
    write_qc_posteriors_summary_from_tables "$qc_dir" "$factor"
    write_qc_removed_table "$qc_dir"

    if [[ -z "$specific_chr" ]]; then
        mark_step_completed "$qc_dir"
    fi

    if [[ $fail_count -gt 0 ]]; then
        log_warn "qc-posteriors-${method} had issues for ${fail_count} chromosome(s)"
    fi
    log_info "Posterior QC totals (this run): in=${total_in} flagged=${total_flagged} kept=${total_kept}"
    log_info "QC'd posteriors: ${qcd_dir}"
}

# Join mapped snpRes (ID=geno) with matched B; write kept snpRes + per-variant QC table.
# Prints: n_in n_flagged n_kept
qc_posteriors_chr() {
    local chr="$1"
    local mapped_file="$2"
    local matched_file="$3"
    local qcd_file="$4"
    local qc_table="$5"
    local factor="$6"

    local hdr
    hdr=$(head -1 "$matched_file")
    local geno_col b_col
    geno_col=$(echo "$hdr" | awk -F'\t' '{
        for (i=1;i<=NF;i++) if ($i=="GENO_ID" || $i=="geno_snpid") {print i; exit}
    }')
    b_col=$(echo "$hdr" | awk -F'\t' '{
        for (i=1;i<=NF;i++) if ($i=="B" || $i=="BETA") {print i; exit}
    }')
    if [[ -z "$geno_col" ]] || [[ -z "$b_col" ]]; then
        log_error "chr${chr}: matched file missing GENO_ID/B columns"
        echo -e "ID\tA1\tA2\tFreq\tEffect\tSE\tPIP" > "$qcd_file"
        echo -e "ID\tB\tEffect\tflagged\tfive_x_abs_B\tabs_ratio" > "$qc_table"
        echo "0 0 0"
        return 1
    fi

    awk -F'\t' -v OFS='\t' -v geno_col="$geno_col" -v b_col="$b_col" -v factor="$factor" '
        BEGIN { n_in=0; n_flag=0; n_keep=0 }
        FNR==NR {
            if (FNR==1) next
            gid=$geno_col
            if (gid=="" || gid=="NA" || gid==".") next
            beta[gid]=$b_col+0
            next
        }
        FNR==1 {
            print "ID","A1","A2","Freq","Effect","SE","PIP" > qcd
            print "ID","B","Effect","flagged","five_x_abs_B","abs_ratio" > qct
            next
        }
        {
            id=$1; effect=$5+0
            if (!(id in beta)) {
                # no matching sumstat beta — keep (cannot flag)
                print $0 > qcd
                print id, "NA", effect, 0, "NA", "NA" > qct
                n_in++; n_keep++; next
            }
            b=beta[id]
            ab = (b < 0 ? -b : b)
            ae = (effect < 0 ? -effect : effect)
            flagged=0
            if (ae > factor * ab) flagged=1
            five = sprintf("%.6g", factor * ab)
            if (ab == 0) ratio = (ae > 0 ? "Inf" : "0")
            else ratio = sprintf("%.6g", ae / ab)
            print id, b, effect, flagged, five, ratio > qct
            n_in++
            if (flagged) n_flag++
            else { print $0 > qcd; n_keep++ }
        }
        END { print n_in+0, n_flag+0, n_keep+0 }
    ' qcd="$qcd_file" qct="$qc_table" "$matched_file" "$mapped_file"
}

write_qc_posteriors_summary() {
    local qc_dir="$1"
    local factor="$2"
    local total_in="$3"
    local total_flagged="$4"
    local total_kept="$5"
    local summary="${qc_dir}/summary.tsv"
    local pct="0.00"
    if [[ "$total_in" -gt 0 ]]; then
        pct=$(awk -v a="$total_flagged" -v b="$total_in" 'BEGIN {printf "%.4f", 100*a/b}')
    fi
    {
        echo -e "metric\tvalue"
        echo -e "effect_vs_beta_factor\t${factor}"
        echo -e "n_variants\t${total_in}"
        echo -e "n_flagged\t${total_flagged}"
        echo -e "n_kept\t${total_kept}"
        echo -e "pct_flagged\t${pct}"
    } > "$summary"
    log_info "Wrote ${summary}"
}

# Aggregate chr*_qc.tsv (cols: ID B Effect flagged) into summary.tsv.
write_qc_posteriors_summary_from_tables() {
    local qc_dir="$1"
    local factor="$2"
    local total_in=0 total_flagged=0 total_kept=0
    local f
    for f in "${qc_dir}"/chr*_qc.tsv; do
        [[ -f "$f" ]] || continue
        local counts
        counts=$(awk -F'\t' 'NR>1 {
            n++
            if ($4+0==1) f++
            else k++
        } END { print n+0, f+0, k+0 }' "$f")
        total_in=$((total_in + $(echo "$counts" | awk '{print $1}')))
        total_flagged=$((total_flagged + $(echo "$counts" | awk '{print $2}')))
        total_kept=$((total_kept + $(echo "$counts" | awk '{print $3}')))
    done
    write_qc_posteriors_summary "$qc_dir" "$factor" "$total_in" "$total_flagged" "$total_kept"
}

# Variants that fail |Effect| > factor * |B|, one row per flagged posterior.
# five_x_abs_B is the threshold |Effect| is compared with. abs_ratio is |Effect|/|B|.
write_qc_removed_table() {
    local qc_dir="$1"
    local out="${qc_dir}/removed.tsv"
    local tmp="${out}.tmp.$$"
    {
        echo -e "chr\tID\tB\tEffect\tfive_x_abs_B\tabs_ratio"
        local f base chr
        for f in "${qc_dir}"/chr*_qc.tsv; do
            [[ -f "$f" ]] || continue
            base=$(basename "$f" _qc.tsv)
            chr="${base#chr}"
            awk -F'\t' -v OFS='\t' -v chr="$chr" 'NR>1 && $4+0==1 { print chr, $1, $2, $3, $5, $6 }' "$f"
        done
    } > "$tmp"
    mv "$tmp" "$out"
    log_info "Wrote ${out}"
}
