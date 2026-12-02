% =========================================================================
% Experiment E3: Load-Level Sensitivity on IEEE 30-Bus with VPL
% Manuscript: "A Drift-Modulated Fick's Law Algorithm for AC Optimal Power
%              Flow under Valve-Point Loading Effects"
% Author:      Santiago Fabricio Torres Vacacela (ORCID: 0009-0002-3413-3461)
% Environment: MATLAB R2018a (9.4) + MATPOWER 8.1 (3-clause BSD Licence)
% Licence:     3-clause BSD Licence
%
% Usage (set batch_mode below):
%   batch_mode = 0 -> 10-second isolated dry-run (T_max=2 in tempdir) + MIPS 1e-9 check
%   batch_mode = 1 -> Overnight Batch 1: kappa = 0.90 (results_E3_k090/, seed 300)
%   batch_mode = 2 -> Overnight Batch 2: kappa = 1.15 (results_E3_k115/, seed 350)
% =========================================================================
clear; clc; close all;
define_constants;

% -------------------------------------------------------------------------
% SELECT EXECUTION MODE HERE:  0 = 10s test | 1 = kappa 0.90 | 2 = kappa 1.15
% -------------------------------------------------------------------------
batch_mode = 2;

% Lock directory to script location
script_fullpath = mfilename('fullpath');
if ~isempty(script_fullpath)
    [script_dir, ~, ~] = fileparts(script_fullpath);
    cd(script_dir);
else
    script_dir = pwd;
end

% -------------------------------------------------------------------------
% NETWORK & VPL PARAMETERS (EXACT SECTION 3 IEEE 30-BUS MODEL)
% -------------------------------------------------------------------------
P_min_limits = [50,  20,  15,  10,  10,  12];
P_max_limits = [200, 80,  50,  35,  30,  40];

% >>> PEGAR AQUI las 6 filas exactas de cost_coeffs [a, b, c, d, e] de AC_OPF_Benchmark_Suite.m <<<
cost_coeffs = [
    0.00375,  2.00,  0,  18.0,  0.037;
    0.01750,  1.75,  0,  16.0,  0.038;
    0.06250,  1.00,  0,  14.0,  0.040;
    0.00834,  3.25,  0,  12.0,  0.045;
    0.02500,  3.00,  0,  13.0,  0.042;
    0.02500,  3.00,  0,  13.5,  0.041];

if batch_mode == 0
    fprintf('===========================================================================\n');
    fprintf('  MODO 0: CHEQUEO MIPS 1e-9 (E2) + PRUEBA AISLADA DE 10 SEGUNDOS (E3)\n');
    fprintf('===========================================================================\n');
    % 1. Optional 2-second MIPS 1e-9 tolerance check on E2 (kappa = 1.00, No-VPL)
    mpc_e2 = build_ieee30_e3(1.00, P_min_limits, P_max_limits, cost_coeffs);
    r_def  = runopf(mpc_e2, mpoption('out.all', 0, 'verbose', 0));
    r_str  = runopf(mpc_e2, mpoption('out.all', 0, 'verbose', 0, ...
                    'mips.costtol', 1e-9, 'mips.gradtol', 1e-9, 'mips.feastol', 1e-9));
    fprintf('  E2 MIPS default tol : ok=%d | Cost = %.6f $/h\n', r_def.success, r_def.f);
    fprintf('  E2 MIPS strict 1e-9 : ok=%d | Cost = %.6f $/h (diff vs PSO 802.8991 = %+.6f $/h)\n', ...
        r_str.success, r_str.f, r_str.f - 802.8991);

    % 2. Isolated dry-run (T_max = 2, 1 run) in Windows tempdir for both kappas
    tmp_root = fullfile(tempdir, ['E3_dryrun_' datestr(now, 'yyyymmdd_HHMMSS')]);
    mkdir(tmp_root);
    cleanup_obj = onCleanup(@() safe_rmdir(tmp_root));
    run_e3_batch(0.90, 300, 1, 2, 50, fullfile(tmp_root, 'test_k090'), P_min_limits, P_max_limits, cost_coeffs);
    run_e3_batch(1.15, 350, 1, 2, 50, fullfile(tmp_root, 'test_k115'), P_min_limits, P_max_limits, cost_coeffs);
    fprintf('\n>>> [PASS] PRUEBA AISLADA COMPLETADA SIN ERRORES. LISTO PARA ESTA NOCHE (batch_mode = 1). <<<\n');

elseif batch_mode == 1
    out_dir = fullfile(script_dir, 'results_E3_k090');
    run_e3_batch(0.90, 300, 10, 400, 50, out_dir, P_min_limits, P_max_limits, cost_coeffs);

elseif batch_mode == 2
    out_dir = fullfile(script_dir, 'results_E3_k115');
    run_e3_batch(1.15, 350, 10, 400, 50, out_dir, P_min_limits, P_max_limits, cost_coeffs);
else
    error('batch_mode debe ser 0 (test), 1 (kappa=0.90) o 2 (kappa=1.15).');
end


% =========================================================================
% CORE BATCH RUNNER FOR E3
% =========================================================================
function run_e3_batch(kappa, base_seed, total_runs, T_max, N, output_dir, P_min_limits, P_max_limits, cost_coeffs)
    define_constants;
    if ~exist(output_dir, 'dir'), mkdir(output_dir); end
    fprintf('\nE3 output directory verified: %s\n', output_dir);

    dim = 11;
    mpc_base = build_ieee30_e3(kappa, P_min_limits, P_max_limits, cost_coeffs);
    Pd_tot = sum(mpc_base.bus(:, PD));
    Qd_tot = sum(mpc_base.bus(:, QD));

    pf_options = mpoption('out.all', 0, 'verbose', 0, ...
        'pf.tol', 1e-8, 'pf.nr.max_it', 10, 'pf.enforce_q_lims', 0);

    % Deterministic quadratic-only interior-point reference (note: E3 objective includes VPL)
    res_opf      = runopf(mpc_base, mpoption('out.all', 0, 'verbose', 0));
    opf_ref_cost = res_opf.f;
    Sf_o = sqrt(res_opf.branch(:,PF).^2 + res_opf.branch(:,QF).^2);
    St_o = sqrt(res_opf.branch(:,PT).^2 + res_opf.branch(:,QT).^2);
    opf_maxL = max(100 * max(Sf_o, St_o) ./ mpc_base.branch(:, RATE_A));
    fprintf('Quadratic-only MIPS reference (kappa=%.2f, PD=%.2f MW, QD=%.2f MVAr): %.4f $/h (MaxL=%.2f%%)\n', ...
        kappa, Pd_tot, Qd_tot, opf_ref_cost, opf_maxL);

    fid_ref = fopen(fullfile(output_dir, 'E3_deterministic_quad_ref.csv'), 'w');
    fprintf(fid_ref, 'system,kappa,PD_MW,QD_MVAr,opf_quad_converged,opf_quad_cost_dh,opf_quad_max_loading_pct\n');
    fprintf(fid_ref, 'IEEE_30_Bus_VPL,%.2f,%.4f,%.4f,%d,%.6f,%.4f\n', ...
        kappa, Pd_tot, Qd_tot, res_opf.success, opf_ref_cost, opf_maxL);
    fclose(fid_ref);

    V_min = 0.95 * ones(1, 6);
    V_max = 1.05 * ones(1, 6);
    lower_bound = [P_min_limits(2:6), V_min];
    upper_bound = [P_max_limits(2:6), V_max];

    % Pre-registered 3 algorithms for E3
    algorithm_names = {'SGCFLA', 'FLA_Drift', 'PSO'};
    num_algs        = numel(algorithm_names);
    k_tag           = sprintf('k%03d', round(kappa * 100));
    mat_file        = fullfile(output_dir, ['E3_' k_tag '_checkpoint.mat']);

    start_run = 1;
    if exist(mat_file, 'file')
        load(mat_file, 'benchmark_costs', 'benchmark_fuel', 'benchmark_maxviol', ...
            'benchmark_feasible', 'benchmark_times', 'benchmark_iterconv', ...
            'benchmark_curves', 'benchmark_Xbest', ...
            'global_best_cost_sgcfla', 'global_best_run_sgcfla', 'global_best_X_sgcfla', 'last_completed_run');
        start_run = last_completed_run + 1;
        fprintf('Resuming E3 (kappa=%.2f) from disk checkpoint at Execution %02d / %02d...\n', kappa, start_run, total_runs);
    else
        benchmark_costs    = zeros(total_runs, num_algs);
        benchmark_fuel     = zeros(total_runs, num_algs);
        benchmark_maxviol  = zeros(total_runs, num_algs);
        benchmark_feasible = zeros(total_runs, num_algs);
        benchmark_times    = zeros(total_runs, num_algs);
        benchmark_iterconv = zeros(total_runs, num_algs);
        benchmark_curves   = zeros(total_runs, T_max, num_algs);
        benchmark_Xbest    = zeros(total_runs, dim, num_algs);

        global_best_cost_sgcfla = inf;
        global_best_run_sgcfla  = 0;
        global_best_X_sgcfla    = zeros(1, dim);
        last_completed_run      = 0;
    end

    fprintf('%s\n', repmat('=', 1, 78));
    fprintf('  EXPERIMENT E3 (kappa = %.2f) | %d PAIRED EXECUTIONS | PD = %.2f MW\n', kappa, total_runs, Pd_tot);
    fprintf('  Algs: SGCFLA, FLA_Drift, PSO | N = %d | T_max = %d | Base Seed = %d\n', N, T_max, base_seed);
    fprintf('%s\n', repmat('=', 1, 78));

    for r = start_run:total_runs
        fprintf('\n%s\n', repmat('-', 1, 78));
        fprintf('  E3 (kappa=%.2f) Execution %02d / %02d  |  Random Seed: %d\n', kappa, r, total_runs, base_seed + r);
        fprintf('%s\n', repmat('-', 1, 78));

        rng(base_seed + r, 'twister');
        X_init_random = rand(N, dim) .* (upper_bound - lower_bound) + lower_bound;
        X_init_opp    = lower_bound + upper_bound - X_init_random;
        X_obl_pool    = [X_init_random; X_init_opp];

        fitness_obl = zeros(2*N, 1);
        for i = 1:2*N
            fitness_obl(i) = evaluate_fitness_vpl(X_obl_pool(i,:), mpc_base, pf_options);
        end
        [~, sort_idx] = sort(fitness_obl);
        X_shared = X_obl_pool(sort_idx(1:N), :);

        for a = 1:num_algs
            alg_label = algorithm_names{a};
            fprintf('  [%d/%d] %-10s | Progress: %3d%%', a, num_algs, alg_label, 0);

            rng(base_seed + r * 1000 + a, 'twister');
            t_start = tic;
            switch a
                case 1
                    [c_val, x_val, conv_val, it_val] = optimise_SGCFLA(X_shared, mpc_base, pf_options, lower_bound, upper_bound, T_max, N, dim);
                case 2
                    [c_val, x_val, conv_val, it_val] = optimise_FLA_Drift(X_shared, mpc_base, pf_options, lower_bound, upper_bound, T_max, N, dim);
                case 3
                    [c_val, x_val, conv_val, it_val] = optimise_PSO(X_shared, mpc_base, pf_options, lower_bound, upper_bound, T_max, N, dim);
            end
            elapsed_t = toc(t_start);

            [~, pure_fuel, max_viol, is_feas] = evaluate_fitness_vpl(x_val, mpc_base, pf_options);

            benchmark_costs(r,a)    = c_val;
            benchmark_fuel(r,a)     = pure_fuel;
            benchmark_maxviol(r,a)  = max_viol;
            benchmark_feasible(r,a) = is_feas;
            benchmark_times(r,a)    = elapsed_t;
            benchmark_iterconv(r,a) = it_val;
            benchmark_curves(r,:,a) = conv_val';
            benchmark_Xbest(r,:,a)  = x_val;

            fprintf(' | Cost: %9.4f $/h | Viol: %.2e | Time: %6.1fs\n', c_val, max_viol, elapsed_t);

            if a == 1 && c_val < global_best_cost_sgcfla
                global_best_cost_sgcfla = c_val;
                global_best_run_sgcfla  = r;
                global_best_X_sgcfla    = x_val;
            end
        end

        last_completed_run = r;
        save(mat_file, ...
            'benchmark_costs', 'benchmark_fuel', 'benchmark_maxviol', ...
            'benchmark_feasible', 'benchmark_times', 'benchmark_iterconv', ...
            'benchmark_curves', 'benchmark_Xbest', 'algorithm_names', ...
            'global_best_cost_sgcfla', 'global_best_run_sgcfla', 'global_best_X_sgcfla', 'last_completed_run');

        export_e3_csvs(output_dir, kappa, r, base_seed, T_max, dim, algorithm_names, ...
            benchmark_costs, benchmark_fuel, benchmark_maxviol, benchmark_feasible, ...
            benchmark_times, benchmark_iterconv, benchmark_curves, benchmark_Xbest, ...
            global_best_X_sgcfla, mpc_base, pf_options);
    end

    % Console Summary
    done_runs = last_completed_run;
    fprintf('\n%s\n', repmat('=', 1, 78));
    fprintf('  E3 (kappa = %.2f) SUMMARY ACROSS %d RUNS (Quad MIPS ref = %.4f $/h)\n', kappa, done_runs, opf_ref_cost);
    fprintf('%s\n', repmat('=', 1, 78));
    fprintf('  %-15s', 'Metric');
    for a = 1:num_algs, fprintf('  %13s', algorithm_names{a}); end
    fprintf('\n  %s\n', repmat('-', 1, 60));

    metric_names = {'Feas_Rate(%)', 'Best_Fit', 'Median_Fit', 'IQR_Fit', 'Feas_Median', 'Med_Time(s)'};
    for m = 1:numel(metric_names)
        fprintf('  %-15s', metric_names{m});
        for a = 1:num_algs
            col_c = benchmark_costs(1:done_runs, a);
            col_f = benchmark_feasible(1:done_runs, a);
            col_u = benchmark_fuel(1:done_runs, a);
            col_t = benchmark_times(1:done_runs, a);
            switch m
                case 1, val = 100 * mean(col_f);
                case 2, val = min(col_c);
                case 3, val = median(col_c);
                case 4, val = prctile(col_c, 75) - prctile(col_c, 25);
                case 5
                    uf = col_u(col_f == 1);
                    if isempty(uf), val = NaN; else, val = median(uf); end
                case 6, val = median(col_t);
            end
            fprintf('  %13.4f', val);
        end
        fprintf('\n');
    end
    fprintf('%s\n', repmat('=', 1, 78));

    % Independent Post-Optimisation Verification (pf.enforce_q_lims = 1)
    run_postrun_qlims_check_e3(output_dir, kappa, done_runs, base_seed, algorithm_names, benchmark_Xbest, mpc_base);

    % Generate SHA-256 Checksums for all CSVs in this batch
    write_sha256_sums(output_dir, sprintf('Experiment E3 (kappa = %.2f)', kappa));
    fprintf('\nE3 (kappa = %.2f) completed. All CSVs + SHA256SUMS.txt saved in: %s\n', kappa, output_dir);
end


function mpc_base = build_ieee30_e3(kappa, P_min_limits, P_max_limits, cost_coeffs)
    define_constants;
    mpc_base = loadcase('case_ieee30');
    mpc_ref  = loadcase('case30');
    mpc_base.branch(:, RATE_A) = mpc_ref.branch(:, RATE_A);
    mpc_base.gen(:, PMIN)      = P_min_limits';
    mpc_base.gen(:, PMAX)      = P_max_limits';
    mpc_base.bus(:, VMIN)      = 0.95;
    mpc_base.bus(:, VMAX)      = 1.05;

    % Uniform load scaling on PD and QD (generator limits unchanged)
    mpc_base.bus(:, PD)        = kappa * mpc_base.bus(:, PD);
    mpc_base.bus(:, QD)        = kappa * mpc_base.bus(:, QD);

    mpc_base.gencost           = zeros(6, 7);
    mpc_base.gencost(:, 1)     = 2;
    mpc_base.gencost(:, 4)     = 3;
    mpc_base.gencost(:, 5:7)   = cost_coeffs(:, 1:3);

    mpc_base.P_min_limits      = P_min_limits;
    mpc_base.P_max_limits      = P_max_limits;
    mpc_base.cost_coeffs       = cost_coeffs;
end


function export_e3_csvs(out_dir, kappa, n_done, base_seed, T_max, dim, algorithm_names, ...
    benchmark_costs, benchmark_fuel, benchmark_maxviol, benchmark_feasible, ...
    benchmark_times, benchmark_iterconv, benchmark_curves, benchmark_Xbest, ...
    global_best_X_sgcfla, mpc_base, pf_options)

    define_constants;
    num_algs = numel(algorithm_names);

    fid = fopen(fullfile(out_dir, 'E3_summary.csv'), 'w');
    fprintf(fid, 'kappa,run,seed,algorithm,best_cost,fuel_cost,max_viol,feasible,iter_conv,time_sec\n');
    for r = 1:n_done
        for a = 1:num_algs
            fprintf(fid, '%.2f,%d,%d,%s,%.6f,%.6f,%.6e,%d,%d,%.4f\n', ...
                kappa, r, base_seed+r, algorithm_names{a}, benchmark_costs(r,a), ...
                benchmark_fuel(r,a), benchmark_maxviol(r,a), ...
                benchmark_feasible(r,a), benchmark_iterconv(r,a), benchmark_times(r,a));
        end
    end
    fclose(fid);

    best_run_idx = zeros(1, num_algs);
    for a = 1:num_algs
        [~, best_run_idx(a)] = min(benchmark_costs(1:n_done, a));
    end
    fid = fopen(fullfile(out_dir, 'E3_convergence.csv'), 'w');
    fprintf(fid, 'iteration');
    for a = 1:num_algs
        alg_str = algorithm_names{a};
        fprintf(fid, ',%s_best,%s_mean,%s_std,%s_median,%s_q25,%s_q75', ...
            alg_str, alg_str, alg_str, alg_str, alg_str, alg_str);
    end
    fprintf(fid, '\n');
    for t = 1:T_max
        fprintf(fid, '%d', t);
        for a = 1:num_algs
            c_slice = benchmark_curves(1:n_done, t, a);
            b_val   = benchmark_curves(best_run_idx(a), t, a);
            fprintf(fid, ',%.6f,%.6f,%.6f,%.6f,%.6f,%.6f', ...
                b_val, mean(c_slice), std(c_slice), median(c_slice), prctile(c_slice, 25), prctile(c_slice, 75));
        end
        fprintf(fid, '\n');
    end
    fclose(fid);

    var_headers = 'P2_MW,P3_MW,P4_MW,P5_MW,P6_MW,VG1_pu,VG2_pu,VG3_pu,VG4_pu,VG5_pu,VG6_pu';
    fid = fopen(fullfile(out_dir, 'E3_best_Xvector.csv'), 'w');
    fprintf(fid, 'run,%s,best_cost\n', var_headers);
    for r = 1:n_done
        fprintf(fid, '%d', r);
        for d = 1:dim, fprintf(fid, ',%.6f', benchmark_Xbest(r,d,1)); end
        fprintf(fid, ',%.6f\n', benchmark_costs(r,1));
    end
    fclose(fid);

    mpc_best = mpc_base;
    mpc_best.gen(2:6, PG) = global_best_X_sgcfla(1:5)';
    mpc_best.gen(1:6, VG) = global_best_X_sgcfla(6:11)';
    res_best = runpf(mpc_best, pf_options);
    if res_best.success == 1
        Pg_final = res_best.gen(:, PG);
        Qg_final = res_best.gen(:, QG);
        Vg_final = res_best.gen(:, VG);
        Pd_total = sum(mpc_base.bus(:, PD));
        Qd_total = sum(mpc_base.bus(:, QD));
        Pg_total = sum(Pg_final);
        Ploss    = Pg_total - Pd_total;
        cc = mpc_base.cost_coeffs;
        unit_costs = cc(:,1).*Pg_final.^2 + cc(:,2).*Pg_final + cc(:,3) + ...
                     abs(cc(:,4).*sin(cc(:,5).*(mpc_base.P_min_limits' - Pg_final)));

        fid = fopen(fullfile(out_dir, 'E3_best_dispatch.csv'), 'w');
        fprintf(fid, 'gen,bus,PG_MW,PGmin_MW,PGmax_MW,QG_MVAr,QGmin_MVAr,QGmax_MVAr,VG_pu,cost_dh\n');
        for k = 1:6
            fprintf(fid, 'G%d,%d,%.4f,%.2f,%.2f,%.4f,%.2f,%.2f,%.4f,%.4f\n', ...
                k, mpc_base.gen(k, GEN_BUS), Pg_final(k), mpc_base.P_min_limits(k), mpc_base.P_max_limits(k), ...
                Qg_final(k), mpc_base.gen(k, QMIN), mpc_base.gen(k, QMAX), Vg_final(k), unit_costs(k));
        end
        fprintf(fid, 'TOTAL,,%.4f,,,%.4f,,,,%.4f\n', Pg_total, sum(Qg_final), sum(unit_costs));
        fprintf(fid, 'DEMAND,,%.4f,,,%.4f,,,,\n', Pd_total, Qd_total);
        fprintf(fid, 'LOSSES,,%.4f,,,,,,,\n', Ploss);
        fclose(fid);
    end
end


function run_postrun_qlims_check_e3(out_dir, kappa, n_done, base_seed, algorithm_names, benchmark_Xbest, mpc_base)
    define_constants;
    num_algs = numel(algorithm_names);
    pv_idx   = find(mpc_base.bus(:, BUS_TYPE) == 2);
    gen_rows = arrayfun(@(b) find(mpc_base.bus(:, BUS_I) == b, 1), mpc_base.gen(:, GEN_BUS));

    pf_q0 = mpoption('out.all', 0, 'verbose', 0, 'pf.tol', 1e-8, 'pf.nr.max_it', 10, 'pf.enforce_q_lims', 0);
    pf_q1 = mpoption('out.all', 0, 'verbose', 0, 'pf.tol', 1e-8, 'pf.nr.max_it', 10, 'pf.enforce_q_lims', 1);

    summary_conv  = zeros(1, num_algs);
    summary_pv2pq = zeros(1, num_algs);
    summary_feas0 = zeros(1, num_algs);
    summary_feas1 = zeros(1, num_algs);
    summary_maxv1 = zeros(1, num_algs);
    summary_vdev  = zeros(1, num_algs);

    fid = fopen(fullfile(out_dir, 'E3_postrun_qlims_verification.csv'), 'w');
    fprintf(fid, 'kappa,run,seed,algorithm,converged_q1,pv_to_pq_count,max_viol_q0,max_viol_q1,feasible_q0,feasible_q1,max_vg_dev_pu,fuel_q0,fuel_q1\n');
    for r = 1:n_done
        for a = 1:num_algs
            x_vec = benchmark_Xbest(r, :, a);
            [~, fuel0, mv0, feas0] = evaluate_fitness_vpl(x_vec, mpc_base, pf_q0);

            mpc_t = mpc_base;
            mpc_t.gen(2:6, PG) = x_vec(1:5)';
            mpc_t.gen(1:6, VG) = x_vec(6:11)';
            res1 = runpf(mpc_t, pf_q1);
            if res1.success == 1
                pv2pq  = sum(res1.bus(pv_idx, BUS_TYPE) ~= 2);
                vg_dev = max(abs(res1.bus(gen_rows, VM) - x_vec(6:11)'));
                [~, fuel1, mv1, ~] = evaluate_fitness_vpl(x_vec, mpc_base, pf_q1);
                all_v_viol = max([0; (0.95 - res1.bus(:, VM))/0.10; (res1.bus(:, VM) - 1.05)/0.10]);
                mv1   = max(mv1, all_v_viol);
                feas1 = double((mv1 <= 1e-4) && (pv2pq == 0));
            else
                pv2pq = -1; vg_dev = NaN; fuel1 = 1e10; mv1 = 1e10; feas1 = 0;
            end
            summary_conv(a)  = summary_conv(a)  + double(res1.success == 1);
            summary_pv2pq(a) = summary_pv2pq(a) + max(0, pv2pq);
            summary_feas0(a) = summary_feas0(a) + feas0;
            summary_feas1(a) = summary_feas1(a) + feas1;
            if feas0 == 1
                summary_maxv1(a) = max(summary_maxv1(a), mv1);
                summary_vdev(a)  = max(summary_vdev(a), vg_dev);
            end
            fprintf(fid, '%.2f,%d,%d,%s,%d,%d,%.6e,%.6e,%d,%d,%.6e,%.6f,%.6f\n', ...
                kappa, r, base_seed+r, algorithm_names{a}, res1.success, pv2pq, mv0, mv1, feas0, feas1, vg_dev, fuel0, fuel1);
        end
    end
    fclose(fid);

    fprintf('\n%s\n', repmat('=', 1, 88));
    fprintf('  E3 (kappa = %.2f) POST-RUN VERIFICATION (pf.enforce_q_lims = 1, %d RUNS x %d ALGS)\n', kappa, n_done, num_algs);
    fprintf('%s\n', repmat('=', 1, 88));
    fprintf('  %-10s | Conv(q=1) | Feas(q=0) | Feas(q=1) | PV->PQ Conv | MaxViol(q=1,feas) | MaxVG_dev\n', 'Algorithm');
    fprintf('  %s\n', repmat('-', 1, 86));
    for a = 1:num_algs
        fprintf('  %-10s |   %2d/%2d   |   %2d/%2d   |   %2d/%2d   |     %3d     |     %.2e      | %.2e\n', ...
            algorithm_names{a}, summary_conv(a), n_done, summary_feas0(a), n_done, ...
            summary_feas1(a), n_done, summary_pv2pq(a), summary_maxv1(a), summary_vdev(a));
    end
    fprintf('%s\n', repmat('=', 1, 88));
end


% -------------------------------------------------------------------------
% OPTIMISATION ALGORITHMS (IDENTICAL TO E1)
% -------------------------------------------------------------------------
function [best_cost, X_best, curve, iter_best] = optimise_SGCFLA(X, mpc, mpopt, lb, ub, Tmax, N, dim)
    fitness = zeros(N, 1);
    for i = 1:N
        fitness(i) = evaluate_fitness_vpl(X(i,:), mpc, mpopt);
    end
    [best_cost, idx_best] = min(fitness);
    X_best     = X(idx_best, :);
    curve      = zeros(Tmax, 1);
    iter_best  = 1;
    C_map      = 0.1 + 0.8 * rand(N, 1);
    range_lims = ub - lb;

    for t = 1:Tmax
        f_range = max(fitness) - min(fitness) + 1e-12;
        alpha   = 1 - (t / Tmax);
        for i = 1:N
            C_map(i) = 1.9999 * min(C_map(i), 1 - C_map(i));
            if C_map(i) < 1e-4 || C_map(i) > 1 - 1e-4
                C_map(i) = 0.1 + 0.8 * rand();
            end
            j = randi(N);
            while j == i, j = randi(N); end

            dist_norm = norm((X(j,:) - X(i,:)) ./ range_lims) + 1e-12;
            J_fick    = -(fitness(j) - fitness(i)) / (dist_norm * f_range);
            J_drift   = (0.5 * alpha) * (sqrt(dim) / dim);
            DOF       = randn(1, dim);

            X_new = X(i,:) + DOF .* (C_map(i) * J_fick)  .* (X(j,:) - X(i,:)) ...
                           + DOF .* (C_map(i) * J_drift) .* (X_best - X(i,:));
            X_new = max(min(X_new, ub), lb);

            f_new = evaluate_fitness_vpl(X_new, mpc, mpopt);
            if f_new < fitness(i)
                X(i,:)     = X_new;
                fitness(i) = f_new;
            end
        end
        [fbest, idx_g] = min(fitness);
        if fbest < best_cost
            best_cost = fbest;
            X_best    = X(idx_g, :);
            iter_best = t;
        end
        curve(t) = best_cost;
        fprintf('\b\b\b\b%3d%%', round(100 * t / Tmax));
    end
end

function [best_cost, X_best, curve, iter_best] = optimise_FLA_Drift(X, mpc, mpopt, lb, ub, Tmax, N, dim)
    fitness = zeros(N, 1);
    for i = 1:N
        fitness(i) = evaluate_fitness_vpl(X(i,:), mpc, mpopt);
    end
    [best_cost, idx_best] = min(fitness);
    X_best     = X(idx_best, :);
    curve      = zeros(Tmax, 1);
    iter_best  = 1;
    range_lims = ub - lb;

    for t = 1:Tmax
        f_range = max(fitness) - min(fitness) + 1e-12;
        alpha   = 1 - (t / Tmax);
        for i = 1:N
            C_rand = rand();
            j = randi(N);
            while j == i, j = randi(N); end

            dist_norm = norm((X(j,:) - X(i,:)) ./ range_lims) + 1e-12;
            J_fick    = -(fitness(j) - fitness(i)) / (dist_norm * f_range);
            J_drift   = (0.5 * alpha) * (sqrt(dim) / dim);
            DOF       = randn(1, dim);

            X_new = X(i,:) + DOF .* (C_rand * J_fick)  .* (X(j,:) - X(i,:)) ...
                           + DOF .* (C_rand * J_drift) .* (X_best - X(i,:));
            X_new = max(min(X_new, ub), lb);

            f_new = evaluate_fitness_vpl(X_new, mpc, mpopt);
            if f_new < fitness(i)
                X(i,:)     = X_new;
                fitness(i) = f_new;
            end
        end
        [fbest, idx_g] = min(fitness);
        if fbest < best_cost
            best_cost = fbest;
            X_best    = X(idx_g, :);
            iter_best = t;
        end
        curve(t) = best_cost;
        fprintf('\b\b\b\b%3d%%', round(100 * t / Tmax));
    end
end

function [best_cost, X_best, curve, iter_best] = optimise_PSO(X, mpc, mpopt, lb, ub, Tmax, N, dim)
    pos   = X;
    v_max = 0.1 * (ub - lb);
    vel   = (rand(N, dim) * 2 - 1) .* v_max;
    w_max = 0.9; w_min = 0.4; c1 = 2.05; c2 = 2.05;

    fitness = zeros(N, 1);
    for i = 1:N
        fitness(i) = evaluate_fitness_vpl(pos(i,:), mpc, mpopt);
    end
    pbest_pos = pos;
    pbest_fit = fitness;
    [best_cost, idx_g] = min(fitness);
    X_best    = pos(idx_g, :);
    curve     = zeros(Tmax, 1);
    iter_best = 1;

    for t = 1:Tmax
        w  = w_max - (w_max - w_min) * (t / Tmax);
        r1 = rand(N, dim);
        r2 = rand(N, dim);
        vel = w .* vel + c1 .* r1 .* (pbest_pos - pos) + c2 .* r2 .* (X_best - pos);
        vel = max(min(vel, v_max), -v_max);
        pos = pos + vel;
        pos = max(min(pos, ub), lb);

        for i = 1:N
            f_new = evaluate_fitness_vpl(pos(i,:), mpc, mpopt);
            if f_new < pbest_fit(i)
                pbest_fit(i)   = f_new;
                pbest_pos(i,:) = pos(i,:);
            end
        end
        [fbest, idx_g] = min(pbest_fit);
        if fbest < best_cost
            best_cost = fbest;
            X_best    = pbest_pos(idx_g, :);
            iter_best = t;
        end
        curve(t) = best_cost;
        fprintf('\b\b\b\b%3d%%', round(100 * t / Tmax));
    end
end

function [f, base_cost, max_viol, is_feasible] = evaluate_fitness_vpl(X, mpc, mpopt)
    define_constants;
    mpc.gen(2:6, PG) = X(1:5)';
    mpc.gen(1:6, VG) = X(6:11)';

    res = runpf(mpc, mpopt);
    if res.success == 0
        f           = 1e10;
        base_cost   = 1e10;
        max_viol    = 1e10;
        is_feasible = 0;
        return;
    end

    Pg1 = res.gen(1, PG);
    Pg  = [Pg1; X(1:5)'];

    cc = mpc.cost_coeffs;
    base_cost = sum(cc(:,1).*Pg.^2 + cc(:,2).*Pg + cc(:,3) + ...
                    abs(cc(:,4).*sin(cc(:,5).*(mpc.P_min_limits' - Pg))));

    Pmin_1   = mpc.P_min_limits(1);
    Pmax_1   = mpc.P_max_limits(1);
    P1_range = Pmax_1 - Pmin_1;
    viol_P1  = max([0, (Pmin_1 - Pg1) / P1_range, (Pg1 - Pmax_1) / P1_range]);

    pq_idx = find(res.bus(:, BUS_TYPE) == 1);
    V      = res.bus(pq_idx, VM);
    viol_V = max(0, 0.95 - V) / 0.10 + max(0, V - 1.05) / 0.10;

    Qg      = res.gen(:, QG);
    Qmax    = res.gen(:, QMAX);
    Qmin    = res.gen(:, QMIN);
    Q_range = max(1, Qmax - Qmin);
    viol_Q  = max(0, Qg - Qmax) ./ Q_range + max(0, Qmin - Qg) ./ Q_range;

    Sf       = sqrt(res.branch(:, PF).^2 + res.branch(:, QF).^2);
    St       = sqrt(res.branch(:, PT).^2 + res.branch(:, QT).^2);
    S_l      = max(Sf, St);
    S_max    = mpc.branch(:, RATE_A);
    idx_rate = find(S_max > 0);
    viol_S   = max(0, S_l(idx_rate) - S_max(idx_rate)) ./ S_max(idx_rate);

    sum_sq_viol  = viol_P1^2 + sum(viol_V.^2) + sum(viol_Q.^2) + sum(viol_S.^2);
    sum_lin_viol = viol_P1 + sum(viol_V) + sum(viol_Q) + sum(viol_S);

    pen_total   = 1e5 * sum_lin_viol + 1e7 * sum_sq_viol;
    max_viol    = max([viol_P1; viol_V; viol_Q; viol_S]);
    is_feasible = double(max_viol <= 1e-4);
    f           = base_cost + pen_total;
end

function write_sha256_sums(out_dir, label)
    csv_list = dir(fullfile(out_dir, '*.csv'));
    [~, ord] = sort({csv_list.name});
    csv_list = csv_list(ord);
    fid_sha  = fopen(fullfile(out_dir, 'SHA256SUMS.txt'), 'w');
    fprintf(fid_sha, '# SHA-256 Checksums for %s\n# Generated: %s\n', label, datestr(now, 'yyyy-mm-dd HH:MM:SS'));
    for k = 1:numel(csv_list)
        fpath = fullfile(out_dir, csv_list(k).name);
        md  = java.security.MessageDigest.getInstance('SHA-256');
        fid = fopen(fpath, 'rb'); raw = fread(fid, inf, '*uint8'); fclose(fid);
        md.update(raw);
        h_hex = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2)', 1, []));
        fprintf(fid_sha, '%s  %s\n', h_hex, csv_list(k).name);
    end
    fclose(fid_sha);
end

function safe_rmdir(d)
    try
        if exist(d, 'dir'), rmdir(d, 's'); end
    catch
    end
end