#!/bin/bash
# pgscalculator v2 - run command

declare -A STEP_GROUPS
STEP_GROUPS=([prep]="prep-genotypes prep-ldref prep-ldref-ldpred2 prep-inclusion-list prep-inclusion-list-ldpred2" [sumstat]="format-sumstat filter-variants" [weights]="calc-posteriors format-posteriors qc-posteriors-sbayesr calc-benchmark" [score]="calc-score" [finalize]="combine-scores finalize-output")
STEP_GROUP_ORDER=("prep" "sumstat" "weights" "score" "finalize")

format_elapsed() {
    local secs="$1"
    if [[ -z "$secs" ]] || ! [[ "$secs" =~ ^[0-9]+$ ]]; then
        echo "NA"
        return
    fi
    local h=$((secs/3600))
    local m=$(((secs%3600)/60))
    local s=$((secs%60))
    printf "%02d:%02d:%02d" "$h" "$m" "$s"
}

# Run missing format/filter for a method without honoring --force.
# --force applies to the products named in this command, not to prerequisites
# that were already completed.
run_step_unforced() {
    local saved="${FORCE:-0}"
    FORCE=0
    run_single_step "$@"
    local rc=$?
    FORCE="$saved"
    return $rc
}

ensure_method_inputs() {
    local sumstat_name="$1"
    local method="$2"
    local sumstat_dir formatted filtered
    sumstat_dir=$(get_sumstat_dir "${CFG_OUTDIR}" "$sumstat_name")
    formatted=$(get_sumstat_step_dir "$sumstat_dir" "formatted")
    if ! ls "${formatted}"/chr*.tsv >/dev/null 2>&1; then
        run_step_unforced "format-sumstat" "$sumstat_name" || return 1
    fi
    filtered=$(get_method_filtered_dir "$sumstat_dir" "$method")
    if ! ls "${filtered}"/chr*_filtered.tsv >/dev/null 2>&1; then
        CFG_METHOD="$method" run_step_unforced "filter-variants" "$sumstat_name" || {
            unset CFG_METHOD || true
            return 1
        }
        unset CFG_METHOD || true
    fi
}

run_explicit_products() {
    local sumstat_name="$1"
    local method

    log_substep "Running requested products: ${CFG_PRODUCTS}"
    for method in $(product_methods); do
        ensure_method_inputs "$sumstat_name" "$method" || return 1
    done

    for method in $(product_methods); do
        if product_enabled "$method" posteriors; then
            if [[ "$method" == "ldpred2" ]]; then
                CFG_METHOD="$method" run_single_step "calc-ldpred2" "$sumstat_name" || return 1
            else
                CFG_METHOD="$method" run_single_step "calc-posteriors" "$sumstat_name" || return 1
            fi
            CFG_METHOD="$method" run_single_step "format-posteriors" "$sumstat_name" || return 1
        fi
        if product_enabled "$method" qc; then
            run_single_step "qc-posteriors-${method}" "$sumstat_name" || return 1
            local sumstat_dir qcd_dir
            sumstat_dir=$(get_sumstat_dir "${CFG_OUTDIR}" "$sumstat_name")
            qcd_dir=$(get_method_posteriors_mapped_dir "$sumstat_dir" "${method}_qcd")
            if method_dir_has_snpres_data "$qcd_dir"; then
                CFG_METHOD="${method}_qcd" run_single_step "calc-score" "$sumstat_name" || {
                    unset CFG_METHOD || true
                    return 1
                }
            else
                log_warn "${method}-qc produced no QC'd posteriors in ${qcd_dir}; skipping scores_${method}_qcd"
            fi
        fi
    done
    unset CFG_METHOD || true

    if product_enabled sbayesr benchmark || product_enabled ldpred2 benchmark; then
        run_single_step "calc-benchmark" "$sumstat_name" || return 1
    fi

    for method in $(product_methods); do
        if product_enabled "$method" scores; then
            CFG_METHOD="$method" run_single_step "calc-score" "$sumstat_name" || {
                unset CFG_METHOD || true
                return 1
            }
        fi
    done
    unset CFG_METHOD || true
    return 0
}

run_pipeline() {
    local sumstat_name="$1" steps_arg="$2" run_all="$3" skip_prep="$4"
    log_step "Running pipeline for: $sumstat_name"
    local pipeline_start_ts
    pipeline_start_ts=$(date +%s)
    # Expose current sumstat name to steps (for tmp/log containment and details reporting)
    if [[ -n "$sumstat_name" ]]; then
        export CFG_SUMSTAT_NAME="$sumstat_name"
    else
        unset CFG_SUMSTAT_NAME || true
    fi
    # Ensure legacy output layouts are migrated into work/
    if [[ -n "$sumstat_name" ]]; then
        local sumstat_dir
        sumstat_dir=$(get_sumstat_dir "${CFG_OUTDIR}" "$sumstat_name")
        migrate_sumstat_all_step_dirs "$sumstat_dir"
    fi
    local -a groups_to_run
    if [[ "$run_all" -eq 1 ]]; then
        groups_to_run=("${STEP_GROUP_ORDER[@]}")
    elif [[ -n "$steps_arg" ]]; then
        IFS="," read -ra groups_to_run <<< "$steps_arg"
    elif [[ "${CFG_PRODUCT_MODE:-legacy}" == "explicit" ]]; then
        groups_to_run=()
    else
        log_error "Must specify --all or --steps"
        exit 1
    fi
    [[ "$skip_prep" -eq 1 ]] && check_step_completed "$(get_prep_dir "${CFG_OUTDIR}")/inclusion_list" && groups_to_run=("${groups_to_run[@]/prep/}")
    local failed=0
    local products_ran=0
    local user_phases=0
    if explicit_user_phases "$steps_arg"; then
        user_phases=1
    fi
    for group in "${groups_to_run[@]}"; do
        [[ -z "$group" ]] && continue
        if [[ "$user_phases" -eq 1 && "$products_ran" -eq 0 && "$group" == "finalize" ]]; then
            run_explicit_products "$sumstat_name" || { failed=1; break; }
            products_ran=1
        fi
        run_step_group "$group" "$sumstat_name" || { failed=1; break; }
    done
    if [[ "$failed" -eq 0 && "$user_phases" -eq 1 && "$products_ran" -eq 0 ]]; then
        run_explicit_products "$sumstat_name" || failed=1
    fi
    local pipeline_end_ts
    pipeline_end_ts=$(date +%s)
    local pipeline_elapsed=$((pipeline_end_ts - pipeline_start_ts))
    if [[ $failed -eq 0 ]]; then
        log_info "Pipeline completed (elapsed=$(format_elapsed "$pipeline_elapsed"))"
    else
        log_error "Pipeline failed (elapsed=$(format_elapsed "$pipeline_elapsed"))"
        exit 1
    fi
}

run_step_group() {
    local group="$1" sumstat_name="$2"; log_substep "Running: $group"

    # The sumstat / weights / score groups are method-aware: the method-
    # parameterised steps run once per active method (CFG_METHODS). This makes a
    # plain `run --all` (or `run --steps sumstat,weights,score`) execute the full
    # sBayesR *and* LDpred2 paths locally, matching what the SLURM driver does by
    # dispatching one method per task. The driver itself never reaches this code
    # with these group names — it remaps them to concrete step names with an
    # explicit --method (see pgscalculator.sh §6.4).
    local methods="${CFG_METHODS:-sbayesr}"
    case "$group" in
        sumstat)
            run_single_step "format-sumstat" "$sumstat_name" || return 1
            local m
            for m in $methods; do
                CFG_METHOD="$m" run_single_step "filter-variants" "$sumstat_name" || { unset CFG_METHOD || true; return 1; }
            done
            unset CFG_METHOD || true
            return 0
            ;;
        weights)
            local m
            for m in $methods; do
                if [[ "$m" == "ldpred2" ]]; then
                    CFG_METHOD="$m" run_single_step "calc-ldpred2" "$sumstat_name" || return 1
                else
                    CFG_METHOD="$m" run_single_step "calc-posteriors" "$sumstat_name" || return 1
                fi
                CFG_METHOD="$m" run_single_step "format-posteriors" "$sumstat_name" || return 1
                if posterior_qc_enabled "$m"; then
                    run_single_step "qc-posteriors-${m}" "$sumstat_name" || return 1
                fi
            done
            # calc-benchmark iterates active methods internally; clear CFG_METHOD
            # so it does not get pinned to the last loop value.
            unset CFG_METHOD || true
            run_single_step "calc-benchmark" "$sumstat_name" || return 1
            return 0
            ;;
        score)
            local m
            for m in $methods; do
                CFG_METHOD="$m" run_single_step "calc-score" "$sumstat_name" || { unset CFG_METHOD || true; return 1; }
                if posterior_qc_enabled "$m"; then
                    local sumstat_dir qcd_dir
                    sumstat_dir=$(get_sumstat_dir "${CFG_OUTDIR}" "$sumstat_name")
                    qcd_dir=$(get_method_posteriors_mapped_dir "$sumstat_dir" "${m}_qcd")
                    if method_dir_has_snpres_data "$qcd_dir"; then
                        CFG_METHOD="${m}_qcd" run_single_step "calc-score" "$sumstat_name" || { unset CFG_METHOD || true; return 1; }
                    else
                        log_warn "${m}.posterior_qc.enabled but no QC'd posteriors in ${qcd_dir}; skipping scores_${m}_qcd"
                    fi
                fi
            done
            unset CFG_METHOD || true
            return 0
            ;;
    esac

    # `--steps` historically refers to step groups (prep/sumstat/posteriors/score),
    # but the wrapper may also pass concrete step names (e.g. combine-scores,finalize-output).
    # Use a default expansion to avoid "unbound variable" under `set -u`.
    local steps="${STEP_GROUPS[$group]-}"
    if [[ -n "$steps" ]]; then
        for step in $steps; do
            run_single_step "$step" "$sumstat_name" || return 1
        done
        return 0
    fi

    # Fallback: treat the token as a single step name.
    run_single_step "$group" "$sumstat_name" || {
        log_error "Unknown step group/step: '$group' (expected one of: ${!STEP_GROUPS[*]} or a concrete step name)"
        return 1
    }
}

run_single_step() {
    local step="$1" sumstat_name="$2"
    local step_start_ts step_end_ts step_elapsed rc
    log_info "Step: $step"
    step_start_ts=$(date +%s)
    rc=0
    case "$step" in
        prep-genotypes) export CFG_STEP_GROUP="prep"; source "${STEPS_DIR}/prep_genotypes.sh"; run_prep_genotypes; rc=$?;;
        prep-ldref) export CFG_STEP_GROUP="prep"; source "${STEPS_DIR}/prep_ldref.sh"; run_prep_ldref; rc=$?;;
        prep-ldref-ldpred2) export CFG_STEP_GROUP="prep"; source "${STEPS_DIR}/prep_ldref_ldpred2.sh"; run_prep_ldref_ldpred2; rc=$?;;
        prep-inclusion-list) export CFG_STEP_GROUP="prep"; source "${STEPS_DIR}/prep_inclusion_list.sh"; run_prep_inclusion_list; rc=$?;;
        prep-inclusion-list-ldpred2) export CFG_STEP_GROUP="prep"; source "${STEPS_DIR}/prep_inclusion_list_ldpred2.sh"; run_prep_inclusion_list_ldpred2; rc=$?;;
        prep-inclusion-list-ldpred2-combine) export CFG_STEP_GROUP="prep"; source "${STEPS_DIR}/prep_inclusion_list_ldpred2.sh"; run_prep_inclusion_list_ldpred2_combine; rc=$?;;
        prep-inclusion-combine) export CFG_STEP_GROUP="prep"; source "${STEPS_DIR}/prep_inclusion_list.sh"; run_prep_inclusion_list_combine; rc=$?;;
        format-sumstat) source "${STEPS_DIR}/format_sumstat.sh"; run_format_sumstat "$sumstat_name"; rc=$?;;
        # filter-variants: method dispatch via CFG_METHOD env var (set from
        # --method by bin/pgscalculator). Default falls back to sbayesr inside
        # run_filter_variants. Per-method driver loops (one filter-variants
        # invocation per requested method) belong to the §6.4 wrapper commit
        # and are intentionally not threaded here yet.
        filter-variants) source "${STEPS_DIR}/filter_variants.sh"; run_filter_variants "$sumstat_name" "" "${CFG_METHOD:-sbayesr}"; rc=$?;;
        calc-posteriors) source "${STEPS_DIR}/calc_posteriors.sh"; run_calc_posteriors "$sumstat_name" ""; rc=$?;;
        calc-ldpred2) source "${STEPS_DIR}/calc_ldpred2.sh"; run_calc_ldpred2 "$sumstat_name"; rc=$?;;
        # format-posteriors: method via CFG_METHOD / --method (default sbayesr).
        format-posteriors) source "${STEPS_DIR}/format_posteriors.sh"; run_format_posteriors "$sumstat_name" "" "${CFG_METHOD:-sbayesr}"; rc=$?;;
        qc-posteriors-sbayesr) source "${STEPS_DIR}/qc_posteriors_sbayesr.sh"; run_qc_posteriors_sbayesr "$sumstat_name" ""; rc=$?;;
        qc-posteriors-ldpred2) source "${STEPS_DIR}/qc_posteriors_sbayesr.sh"; run_qc_posteriors_ldpred2 "$sumstat_name" ""; rc=$?;;
        calc-score) source "${STEPS_DIR}/calc_score.sh"; run_calc_score "$sumstat_name" "" "${CFG_METHOD:-sbayesr}"; rc=$?;;
        combine-scores) source "${STEPS_DIR}/combine_scores.sh"; run_combine_scores "$sumstat_name"; rc=$?;;
        finalize-output) source "${STEPS_DIR}/finalize_output.sh"; run_finalize_output "$sumstat_name"; rc=$?;;
        calc-benchmark) source "${STEPS_DIR}/calc_benchmark.sh"; run_calc_benchmark "$sumstat_name"; rc=$?;;
        *) rc=1;;
    esac
    step_end_ts=$(date +%s)
    step_elapsed=$((step_end_ts - step_start_ts))
    if [[ $rc -eq 0 ]]; then
        log_info "Step completed: ${step} (elapsed=$(format_elapsed "$step_elapsed"))"
    else
        log_error "Step failed: ${step} (elapsed=$(format_elapsed "$step_elapsed"))"
    fi
    return $rc
}
