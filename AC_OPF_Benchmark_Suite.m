% =========================================================================
% AC-OPF Benchmark and Ablation Suite for the IEEE 30-Bus Test System
% Manuscript: "A Smoluchowski-Guided Chaotic Fick's Law Algorithm for AC
%              Optimal Power Flow under Valve-Point Loading Effects"
% Author:      Santiago Fabricio Torres Vacacela (ORCID: 0009-0002-3413-3461)
% Environment: MATLAB R2018a (9.4) + MATPOWER 8.1 (3-clause BSD Licence)
% Licence:     3-clause BSD Licence
%
% Evaluates 6 algorithms across 30 paired independent runs (N=50, T_max=400):
%   1) SGCFLA     (Proposed unified anisotropic covariance + scalar Tent Map)
%   2) FLA_Orig   (Compact two-phase FLA baseline)
%   3) FLA_Tent   (Two-phase FLA + D-dimensional Tent Map)
%   4) FLA_Drift  (Unified anisotropic covariance + uniform PRNG)
%   5) PSO        (Canonical Particle Swarm Optimisation)
%   6) GWO        (Grey Wolf Optimiser with in-place greedy selection)
%
% Reproducibility Protocol:
%   - Shared OBL initial pool per run r: rng(100 + r, 'twister') (2N=100 FE)
%   - Algorithm stream (a = 1..6):       rng(100 + 1000*r + a, 'twister')
%   - Budget per algorithm call:         N + N*T_max = 20,050 FE
%   - Search AC-PF:  NR, tol=1e-8, max_it=10, pf.enforce_q_lims=0
%   - Post-run check: Independent AC-PF with pf.enforce_q_lims=1 (180 runs)
% =========================================================================
clear; clc; close all;

% 0. Enforce Working Directory and Verify Write Permissions Immediately
script_fullpath = mfilename('fullpath');
if ~isempty(script_fullpath)
    [script_dir, ~, ~] = fileparts(script_fullpath);
    cd(script_dir);
end
output_dir = pwd;

test_fid = fopen(fullfile(output_dir, 'write_permission_check.tmp'), 'w');
if test_fid == -1
    output_dir = fullfile(getenv('USERPROFILE'), 'Desktop', 'SGCFLA_Q1_Results');
    if ~exist(output_dir, 'dir'), mkdir(output_dir); end
    cd(output_dir);
else
    fclose(test_fid);
    delete(fullfile(output_dir, 'write_permission_check.tmp'));
end
fprintf('Working and output directory verified: %s\n', output_dir);

% 1. Experimental Configuration
total_runs = 30;
base_seed  = 100;

% 2. Network and Generator Parameters (Standard IEEE 30-Bus @ 283.4 MW)
P_min_limits = [50,  20,  15,  10,  10,  12];
P_max_limits = [200, 80,  50,  35,  30,  40];
cost_coeffs  = [
    0.00375,  2.00,  0,  18.0,  0.037;
    0.01750,  1.75,  0,  16.0,  0.038;
    0.06250,  1.00,  0,  14.0,  0.040;
    0.00834,  3.25,  0,  12.0,  0.045;
    0.02500,  3.00,  0,  13.0,  0.042;
    0.02500,  3.00,  0,  13.5,  0.041];

define_constants;
mpc_base = loadcase('case_ieee30');
mpc_ref  = loadcase('case30');
mpc_base.branch(:, RATE_A) = mpc_ref.branch(:, RATE_A);
mpc_base.gen(:, PMIN)      = P_min_limits';
mpc_base.gen(:, PMAX)      = P_max_limits';

mpc_base.P_min_limits = P_min_limits;
mpc_base.P_max_limits = P_max_limits;
mpc_base.cost_coeffs  = cost_coeffs;

pf_options = mpoption('out.all', 0, 'verbose', 0, ...
    'pf.tol', 1e-8, 'pf.nr.max_it', 10, 'pf.enforce_q_lims', 0);

% 3. Optimiser Hyperparameters
T_max = 400;
dim   = 11;
N     = 50;

V_min = 0.95 * ones(1, 6);
V_max = 1.05 * ones(1, 6);
lower_bound = [P_min_limits(2:6), V_min];
upper_bound = [P_max_limits(2:6), V_max];

% 4. Storage Allocation or Disk-Only Checkpoint Resume
algorithm_names = {'SGCFLA', 'FLA_Orig', 'FLA_Tent', 'FLA_Drift', 'PSO', 'GWO'};
num_algs        = numel(algorithm_names);
mat_file        = fullfile(output_dir, 'SGCFLA_Q1_checkpoint.mat');

start_run = 1;
if exist(mat_file, 'file')
    load(mat_file, 'benchmark_costs', 'benchmark_fuel', 'benchmark_maxviol', ...
        'benchmark_feasible', 'benchmark_times', 'benchmark_iterconv', ...
        'benchmark_curves', 'benchmark_Xbest', ...
        'global_best_cost_sgcfla', 'global_best_run_sgcfla', 'global_best_X_sgcfla', 'last_completed_run');
    start_run = last_completed_run + 1;
    fprintf('Resuming from disk checkpoint at Execution %02d / %02d...\n', start_run, total_runs);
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

fprintf('%s\n', repmat('=', 1, 75));
fprintf('  AC-OPF BENCHMARK AND ABLATION SUITE | %d PAIRED EXECUTIONS\n', total_runs);
fprintf('  System: IEEE 30-Bus (283.4 MW) | N = %d | T_max = %d | Base Seed = %d\n', N, T_max, base_seed);
fprintf('%s\n', repmat('=', 1, 75));

% 5. Main Paired Execution Loop
for r = start_run:total_runs
    fprintf('\n%s\n', repmat('-', 1, 75));
    fprintf('  Execution %02d / %02d  |  Random Seed: %d\n', r, total_runs, base_seed + r);
    fprintf('%s\n', repmat('-', 1, 75));
    
    rng(base_seed + r, 'twister');
    X_init_random = rand(N, dim) .* (upper_bound - lower_bound) + lower_bound;
    X_init_opp    = lower_bound + upper_bound - X_init_random;
    X_obl_pool    = [X_init_random; X_init_opp];
    
    fitness_obl = zeros(2*N, 1);
    for i = 1:2*N
        fitness_obl(i) = evaluate_fitness(X_obl_pool(i,:), mpc_base, pf_options);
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
                [c_val, x_val, conv_val, it_val] = optimise_FLA_Orig(X_shared, mpc_base, pf_options, lower_bound, upper_bound, T_max, N, dim);
            case 3
                [c_val, x_val, conv_val, it_val] = optimise_FLA_Tent(X_shared, mpc_base, pf_options, lower_bound, upper_bound, T_max, N, dim);
            case 4
                [c_val, x_val, conv_val, it_val] = optimise_FLA_Drift(X_shared, mpc_base, pf_options, lower_bound, upper_bound, T_max, N, dim);
            case 5
                [c_val, x_val, conv_val, it_val] = optimise_PSO(X_shared, mpc_base, pf_options, lower_bound, upper_bound, T_max, N, dim);
            case 6
                [c_val, x_val, conv_val, it_val] = optimise_GWO(X_shared, mpc_base, pf_options, lower_bound, upper_bound, T_max, N, dim);
        end
        elapsed_t = toc(t_start);
        
        [~, pure_fuel, max_viol, is_feas] = evaluate_fitness(x_val, mpc_base, pf_options);
        
        benchmark_costs(r,a)    = c_val;
        benchmark_fuel(r,a)     = pure_fuel;
        benchmark_maxviol(r,a)  = max_viol;
        benchmark_feasible(r,a) = is_feas;
        benchmark_times(r,a)    = elapsed_t;
        benchmark_iterconv(r,a) = it_val;
        benchmark_curves(r,:,a) = conv_val';
        benchmark_Xbest(r,:,a)  = x_val;
        
        fprintf(' | Cost: %8.4f $/h | Viol: %.2e | Time: %6.2fs\n', c_val, max_viol, elapsed_t);
        
        if a == 1 && c_val < global_best_cost_sgcfla
            global_best_cost_sgcfla = c_val;
            global_best_run_sgcfla  = r;
            global_best_X_sgcfla    = x_val;
        end
    end
    
    last_completed_run = r;
    try
        save(mat_file, ...
            'benchmark_costs', 'benchmark_fuel', 'benchmark_maxviol', ...
            'benchmark_feasible', 'benchmark_times', 'benchmark_iterconv', ...
            'benchmark_curves', 'benchmark_Xbest', 'algorithm_names', ...
            'global_best_cost_sgcfla', 'global_best_run_sgcfla', 'global_best_X_sgcfla', 'last_completed_run');
    catch ME
        fprintf('  [Warning] Checkpoint .mat save skipped (%s). Exporting incremental CSVs...\n', ME.message);
    end
    
    export_all_csvs(output_dir, r, base_seed, T_max, dim, algorithm_names, ...
        benchmark_costs, benchmark_fuel, benchmark_maxviol, benchmark_feasible, ...
        benchmark_times, benchmark_iterconv, benchmark_curves, benchmark_Xbest, ...
        global_best_X_sgcfla, mpc_base, pf_options);
end

% 6. Console Statistical Summary
done_runs = last_completed_run;
fprintf('\n%s\n', repmat('=', 1, 75));
fprintf('  STATISTICAL SUMMARY ACROSS %d COMPLETED RUNS\n', done_runs);
fprintf('%s\n', repmat('=', 1, 75));
fprintf('  %-12s', 'Metric');
for a = 1:num_algs, fprintf('  %10s', algorithm_names{a}); end
fprintf('\n  %s\n', repmat('-', 1, 75));

metric_names = {'Best', 'Worst', 'Mean', 'Median', 'Std', 'Feas_Rate(%)'};
for m = 1:6
    fprintf('  %-12s', metric_names{m});
    for a = 1:num_algs
        col_c = benchmark_costs(1:done_runs, a);
        col_f = benchmark_feasible(1:done_runs, a);
        switch m
            case 1, val = min(col_c);
            case 2, val = max(col_c);
            case 3, val = mean(col_c);
            case 4, val = median(col_c);
            case 5, val = std(col_c);
            case 6, val = 100 * mean(col_f);
        end
        fprintf('  %10.4f', val);
    end
    fprintf('\n');
end
fprintf('%s\n', repmat('=', 1, 75));

% 7. Independent Post-Optimisation Verification (pf.enforce_q_lims = 1)
run_postrun_qlims_check(output_dir, done_runs, base_seed, algorithm_names, benchmark_Xbest, mpc_base);


% -------------------------------------------------------------------------
% INCREMENTAL CSV EXPORT SUBROUTINE
% -------------------------------------------------------------------------
function export_all_csvs(out_dir, n_done, base_seed, T_max, dim, algorithm_names, ...
    benchmark_costs, benchmark_fuel, benchmark_maxviol, benchmark_feasible, ...
    benchmark_times, benchmark_iterconv, benchmark_curves, benchmark_Xbest, ...
    global_best_X_sgcfla, mpc_base, pf_options)

    define_constants;
    num_algs = numel(algorithm_names);
    P_min_limits = mpc_base.P_min_limits;
    P_max_limits = mpc_base.P_max_limits;
    cost_coeffs  = mpc_base.cost_coeffs;

    mpc_best = mpc_base;
    mpc_best.gen(2:6, PG) = global_best_X_sgcfla(1:5)';
    mpc_best.gen(1:6, VG) = global_best_X_sgcfla(6:11)';
    res_best = runpf(mpc_best, pf_options);

    Pg_final = [res_best.gen(1,PG); global_best_X_sgcfla(1:5)'];
    Qg_final = res_best.gen(1:6, QG);
    Vg_final = res_best.gen(1:6, VG);
    Qg_min   = mpc_base.gen(1:6, QMIN);
    Qg_max   = mpc_base.gen(1:6, QMAX);
    Pd_total = sum(mpc_base.bus(:, PD));
    Qd_total = sum(mpc_base.bus(:, QD));
    Pg_total = sum(Pg_final);
    Ploss    = Pg_total - Pd_total;

    unit_costs = zeros(6,1);
    for k = 1:6
        a_c = cost_coeffs(k,1); b_c = cost_coeffs(k,2); c_c = cost_coeffs(k,3);
        d_c = cost_coeffs(k,4); e_c = cost_coeffs(k,5);
        P_val = Pg_final(k);
        unit_costs(k) = a_c*P_val^2 + b_c*P_val + c_c + abs(d_c*sin(e_c*(P_min_limits(k)-P_val)));
    end

    pq_idx = find(res_best.bus(:, BUS_TYPE) == 1);
    V_pq   = res_best.bus(pq_idx, VM);
    bus_pq = res_best.bus(pq_idx, BUS_I);

    nl     = size(res_best.branch, 1);
    S_from = zeros(nl,1);
    S_to   = zeros(nl,1);
    S_flow = zeros(nl,1);
    S_max  = zeros(nl,1);
    S_pct  = zeros(nl,1);
    for k = 1:nl
        S_from(k) = sqrt(res_best.branch(k,PF)^2 + res_best.branch(k,QF)^2);
        S_to(k)   = sqrt(res_best.branch(k,PT)^2 + res_best.branch(k,QT)^2);
        S_flow(k) = max(S_from(k), S_to(k));
        S_max(k)  = res_best.branch(k, RATE_A);
        if S_max(k) > 0
            S_pct(k) = 100 * S_flow(k) / S_max(k);
        end
    end

    % 1. SGCFLA Convergence History
    all_curves_sgcfla = benchmark_curves(1:n_done, :, 1);
    fid = fopen(fullfile(out_dir, 'convergence_history.csv'), 'w');
    fprintf(fid, 'iteration');
    for r = 1:n_done, fprintf(fid, ',run_%02d', r); end
    fprintf(fid, ',mean,std,median,iqr,best_so_far\n');
    for t = 1:T_max
        col_data = all_curves_sgcfla(:,t);
        fprintf(fid, '%d', t);
        for r = 1:n_done, fprintf(fid, ',%.6f', all_curves_sgcfla(r,t)); end
        q75 = prctile(col_data, 75);
        q25 = prctile(col_data, 25);
        fprintf(fid, ',%.6f,%.6f,%.6f,%.6f,%.6f\n', mean(col_data), std(col_data), median(col_data), q75-q25, min(col_data));
    end
    fclose(fid);

    % 2. SGCFLA Run Summary
    fid = fopen(fullfile(out_dir, 'run_summary.csv'), 'w');
    fprintf(fid, 'run,seed,best_cost,fuel_cost,max_viol,feasible,iter_convergence,time_sec\n');
    for r = 1:n_done
        fprintf(fid, '%d,%d,%.6f,%.6f,%.6e,%d,%d,%.4f\n', ...
            r, base_seed+r, benchmark_costs(r,1), benchmark_fuel(r,1), ...
            benchmark_maxviol(r,1), benchmark_feasible(r,1), benchmark_iterconv(r,1), benchmark_times(r,1));
    end
    fclose(fid);

    % 3. Optimal Dispatch Table
    fid = fopen(fullfile(out_dir, 'best_dispatch.csv'), 'w');
    fprintf(fid, 'gen,bus,PG_MW,PGmin_MW,PGmax_MW,QG_MVAr,QGmin_MVAr,QGmax_MVAr,VG_pu,cost_dh\n');
    for k = 1:6
        fprintf(fid, 'G%d,%d,%.4f,%.2f,%.2f,%.4f,%.2f,%.2f,%.4f,%.4f\n', ...
            k, mpc_base.gen(k, GEN_BUS), Pg_final(k), P_min_limits(k), P_max_limits(k), ...
            Qg_final(k), Qg_min(k), Qg_max(k), Vg_final(k), unit_costs(k));
    end
    fprintf(fid, 'TOTAL,,%.4f,,,%.4f,,,,%.4f\n', Pg_total, sum(Qg_final), sum(unit_costs));
    fprintf(fid, 'DEMAND,,%.4f,,,%.4f,,,,\n', Pd_total, Qd_total);
    fprintf(fid, 'LOSSES,,%.4f,,,,,,,\n', Ploss);
    fclose(fid);

    % 4. Load Bus Voltages
    fid = fopen(fullfile(out_dir, 'best_voltages.csv'), 'w');
    fprintf(fid, 'bus,V_pu,Vmin,Vmax,feasible\n');
    for k = 1:length(pq_idx)
        feas_v = (V_pq(k) >= 0.95 - 1e-4) && (V_pq(k) <= 1.05 + 1e-4);
        fprintf(fid, '%d,%.4f,0.95,1.05,%d\n', bus_pq(k), V_pq(k), feas_v);
    end
    fclose(fid);

    % 5. Transmission Line Flows
    fid = fopen(fullfile(out_dir, 'best_lineflows.csv'), 'w');
    fprintf(fid, 'line,from_bus,to_bus,S_from_MVA,S_to_MVA,S_MVA,Smax_MVA,loading_pct,congested\n');
    for k = 1:nl
        congested = (S_max(k) > 0) && (S_pct(k) > 100.0 + 1e-3);
        fprintf(fid, '%d,%d,%d,%.4f,%.4f,%.4f,%.2f,%.2f,%d\n', ...
            k, res_best.branch(k,F_BUS), res_best.branch(k,T_BUS), ...
            S_from(k), S_to(k), S_flow(k), S_max(k), S_pct(k), congested);
    end
    fclose(fid);

    % 6. Best Decision Vectors
    var_headers = 'P2_MW,P3_MW,P4_MW,P5_MW,P6_MW,VG1_pu,VG2_pu,VG3_pu,VG4_pu,VG5_pu,VG6_pu';
    fid = fopen(fullfile(out_dir, 'best_Xvector.csv'), 'w');
    fprintf(fid, 'run,%s,best_cost\n', var_headers);
    for r = 1:n_done
        fprintf(fid, '%d', r);
        for d = 1:dim, fprintf(fid, ',%.6f', benchmark_Xbest(r,d,1)); end
        fprintf(fid, ',%.6f\n', benchmark_costs(r,1));
    end
    fclose(fid);

    % 7. Master Benchmark and Ablation Summary
    fid = fopen(fullfile(out_dir, 'benchmark_summary_Q1.csv'), 'w');
    fprintf(fid, 'run,seed,algorithm,best_cost,fuel_cost,max_viol,feasible,iter_conv,time_sec\n');
    for r = 1:n_done
        for a = 1:num_algs
            fprintf(fid, '%d,%d,%s,%.6f,%.6f,%.6e,%d,%d,%.4f\n', ...
                r, base_seed+r, algorithm_names{a}, benchmark_costs(r,a), ...
                benchmark_fuel(r,a), benchmark_maxviol(r,a), benchmark_feasible(r,a), ...
                benchmark_iterconv(r,a), benchmark_times(r,a));
        end
    end
    fclose(fid);

    % 8. Benchmark Convergence Profiles
    best_run_idx = zeros(1, num_algs);
    for a = 1:num_algs
        [~, best_run_idx(a)] = min(benchmark_costs(1:n_done, a));
    end

    fid = fopen(fullfile(out_dir, 'benchmark_convergence.csv'), 'w');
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
end


% -------------------------------------------------------------------------
% INDEPENDENT POST-OPTIMISATION REACTIVE-LIMIT VERIFICATION (pf.enforce_q_lims = 1)
% -------------------------------------------------------------------------
function run_postrun_qlims_check(out_dir, n_done, base_seed, algorithm_names, benchmark_Xbest, mpc_base)
    define_constants;
    num_algs = numel(algorithm_names);
    pq_idx   = find(mpc_base.bus(:, BUS_TYPE) == 1);
    pv_idx   = find(mpc_base.bus(:, BUS_TYPE) == 2);
    gen_rows = arrayfun(@(b) find(mpc_base.bus(:, BUS_I) == b, 1), mpc_base.gen(:, GEN_BUS));

    pf_q0 = mpoption('out.all', 0, 'verbose', 0, 'pf.tol', 1e-8, 'pf.nr.max_it', 10, 'pf.enforce_q_lims', 0);
    pf_q1 = mpoption('out.all', 0, 'verbose', 0, 'pf.tol', 1e-8, 'pf.nr.max_it', 10, 'pf.enforce_q_lims', 1);

    fid = fopen(fullfile(out_dir, 'postrun_qlims_verification.csv'), 'w');
    fprintf(fid, 'run,seed,algorithm,converged_q1,pv_to_pq_count,max_viol_q0,max_viol_q1,feasible_q0,feasible_q1,max_vg_dev_pu,fuel_q0,fuel_q1\n');
    for r = 1:n_done
        for a = 1:num_algs
            x_vec = benchmark_Xbest(r, :, a);
            [~, fuel0, mv0, feas0] = evaluate_fitness(x_vec, mpc_base, pf_q0);
            
            mpc_t = mpc_base;
            mpc_t.gen(2:6, PG) = x_vec(1:5)';
            mpc_t.gen(1:6, VG) = x_vec(6:11)';
            res1 = runpf(mpc_t, pf_q1);
            if res1.success == 1
                pv2pq  = sum(res1.bus(pv_idx, BUS_TYPE) ~= 2);
                vg_dev = max(abs(res1.bus(gen_rows, VM) - x_vec(6:11)'));
                [~, fuel1, mv1, feas1_raw] = evaluate_fitness(x_vec, mpc_base, pf_q1);
                all_v_viol = max([0; (0.95 - res1.bus(:, VM))/0.10; (res1.bus(:, VM) - 1.05)/0.10]);
                mv1   = max(mv1, all_v_viol);
                feas1 = double((mv1 <= 1e-4) && (pv2pq == 0));
            else
                pv2pq = -1; vg_dev = NaN; fuel1 = 1e10; mv1 = 1e10; feas1 = 0;
            end
            fprintf(fid, '%d,%d,%s,%d,%d,%.6e,%.6e,%d,%d,%.6e,%.6f,%.6f\n', ...
                r, base_seed+r, algorithm_names{a}, res1.success, pv2pq, mv0, mv1, feas0, feas1, vg_dev, fuel0, fuel1);
        end
    end
    fclose(fid);
    fprintf('Independent post-run verification saved: postrun_qlims_verification.csv\n');
end


% -------------------------------------------------------------------------
% OPTIMISATION ALGORITHM DEFINITIONS
% -------------------------------------------------------------------------

function [best_cost, X_best, curve, iter_best] = optimise_SGCFLA(X, mpc, mpopt, lb, ub, Tmax, N, dim)
    fitness = zeros(N, 1);
    for i = 1:N
        fitness(i) = evaluate_fitness(X(i,:), mpc, mpopt);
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
            
            f_new = evaluate_fitness(X_new, mpc, mpopt);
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

function [best_cost, X_best, curve, iter_best] = optimise_FLA_Orig(X, mpc, mpopt, lb, ub, Tmax, N, dim)
    fitness = zeros(N, 1);
    for i = 1:N
        fitness(i) = evaluate_fitness(X(i,:), mpc, mpopt);
    end
    [best_cost, idx_best] = min(fitness);
    X_best     = X(idx_best, :);
    curve      = zeros(Tmax, 1);
    iter_best  = 1;
    range_lims = ub - lb;
    
    for t = 1:Tmax
        TF = sinh(t / Tmax);
        for i = 1:N
            superior_idx = find(fitness < fitness(i));
            if isempty(superior_idx)
                j = randi(N);
            else
                j = superior_idx(randi(length(superior_idx)));
            end
            
            DOF = rand(1, dim);
            if TF < 0.5
                dist_norm = norm((X(j,:) - X(i,:)) ./ range_lims) + 1e-12;
                J = -(fitness(j) - fitness(i)) / dist_norm;
                X_new = X(i,:) + DOF .* J .* (X(j,:) - X(i,:));
            else
                Q_teo = exp(-fitness(i) / (max(fitness) + 1e-12));
                X_new = X_best + DOF .* Q_teo .* (X(j,:) - X(i,:));
            end
            X_new = max(min(X_new, ub), lb);
            
            f_new = evaluate_fitness(X_new, mpc, mpopt);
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

function [best_cost, X_best, curve, iter_best] = optimise_FLA_Tent(X, mpc, mpopt, lb, ub, Tmax, N, dim)
    fitness = zeros(N, 1);
    for i = 1:N
        fitness(i) = evaluate_fitness(X(i,:), mpc, mpopt);
    end
    [best_cost, idx_best] = min(fitness);
    X_best     = X(idx_best, :);
    curve      = zeros(Tmax, 1);
    iter_best  = 1;
    range_lims = ub - lb;
    C_map      = 0.1 + 0.8 * rand(N, dim);
    
    for t = 1:Tmax
        TF = sinh(t / Tmax);
        for i = 1:N
            C_map(i,:) = 1.9999 * min(C_map(i,:), 1 - C_map(i,:));
            bad_idx = (C_map(i,:) < 1e-4) | (C_map(i,:) > 1 - 1e-4);
            if any(bad_idx)
                C_map(i, bad_idx) = 0.1 + 0.8 * rand(1, sum(bad_idx));
            end
            
            superior_idx = find(fitness < fitness(i));
            if isempty(superior_idx)
                j = randi(N);
            else
                j = superior_idx(randi(length(superior_idx)));
            end
            
            if TF < 0.5
                dist_norm = norm((X(j,:) - X(i,:)) ./ range_lims) + 1e-12;
                J = -(fitness(j) - fitness(i)) / dist_norm;
                X_new = X(i,:) + C_map(i,:) .* J .* (X(j,:) - X(i,:));
            else
                Q_teo = exp(-fitness(i) / (max(fitness) + 1e-12));
                X_new = X_best + C_map(i,:) .* Q_teo .* (X(j,:) - X(i,:));
            end
            X_new = max(min(X_new, ub), lb);
            
            f_new = evaluate_fitness(X_new, mpc, mpopt);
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
        fitness(i) = evaluate_fitness(X(i,:), mpc, mpopt);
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
            
            f_new = evaluate_fitness(X_new, mpc, mpopt);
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
        fitness(i) = evaluate_fitness(pos(i,:), mpc, mpopt);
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
            f_new = evaluate_fitness(pos(i,:), mpc, mpopt);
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

function [best_cost, X_best, curve, iter_best] = optimise_GWO(X, mpc, mpopt, lb, ub, Tmax, N, dim)
    fitness = zeros(N, 1);
    for i = 1:N
        fitness(i) = evaluate_fitness(X(i,:), mpc, mpopt);
    end
    [fit_sorted, sort_idx] = sort(fitness);
    alpha_pos = X(sort_idx(1), :); alpha_fit = fit_sorted(1);
    beta_pos  = X(sort_idx(2), :); beta_fit  = fit_sorted(2);
    delta_pos = X(sort_idx(3), :); delta_fit = fit_sorted(3);
    best_cost = alpha_fit;
    X_best    = alpha_pos;
    curve     = zeros(Tmax, 1);
    iter_best = 1;
    
    for t = 1:Tmax
        a = 2 - 2 * (t / Tmax);
        for i = 1:N
            A1 = 2*a*rand(1,dim) - a; C1 = 2*rand(1,dim);
            A2 = 2*a*rand(1,dim) - a; C2 = 2*rand(1,dim);
            A3 = 2*a*rand(1,dim) - a; C3 = 2*rand(1,dim);
            
            D_alpha = abs(C1 .* alpha_pos - X(i,:));
            D_beta  = abs(C2 .* beta_pos  - X(i,:));
            D_delta = abs(C3 .* delta_pos - X(i,:));
            
            X1 = alpha_pos - A1 .* D_alpha;
            X2 = beta_pos  - A2 .* D_beta;
            X3 = delta_pos - A3 .* D_delta;
            
            X_new = (X1 + X2 + X3) / 3;
            X_new = max(min(X_new, ub), lb);
            
            f_new = evaluate_fitness(X_new, mpc, mpopt);
            if f_new < fitness(i)
                X(i,:)     = X_new;
                fitness(i) = f_new;
            end
        end
        
        for i = 1:N
            if fitness(i) < alpha_fit
                delta_fit = beta_fit;  delta_pos = beta_pos;
                beta_fit  = alpha_fit; beta_pos  = alpha_pos;
                alpha_fit = fitness(i); alpha_pos = X(i,:);
            elseif fitness(i) < beta_fit
                delta_fit = beta_fit;  delta_pos = beta_pos;
                beta_fit  = fitness(i); beta_pos  = X(i,:);
            elseif fitness(i) < delta_fit
                delta_fit = fitness(i); delta_pos = X(i,:);
            end
        end
        if alpha_fit < best_cost
            best_cost = alpha_fit;
            X_best    = alpha_pos;
            iter_best = t;
        end
        curve(t) = best_cost;
        fprintf('\b\b\b\b%3d%%', round(100 * t / Tmax));
    end
end

function [f, base_cost, max_viol, is_feasible] = evaluate_fitness(X, mpc, mpopt)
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
    
    cost_coeffs = mpc.cost_coeffs;
    Pmin_limits = mpc.P_min_limits;
    Pmax_limits = mpc.P_max_limits;
    
    base_cost = 0;
    for k = 1:6
        a_c = cost_coeffs(k,1); b_c = cost_coeffs(k,2); c_c = cost_coeffs(k,3);
        d_c = cost_coeffs(k,4); e_c = cost_coeffs(k,5);
        P_val = Pg(k);
        base_cost = base_cost + (a_c*P_val^2 + b_c*P_val + c_c + abs(d_c*sin(e_c*(Pmin_limits(k)-P_val))));
    end
    
    P1_range = Pmax_limits(1) - Pmin_limits(1);
    viol_P1  = max([0, (Pmin_limits(1) - Pg1) / P1_range, (Pg1 - Pmax_limits(1)) / P1_range]);
    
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
    
    pen_total = 1e5 * sum_lin_viol + 1e7 * sum_sq_viol;
    
    max_viol    = max([viol_P1; viol_V; viol_Q; viol_S]);
    is_feasible = double(max_viol <= 1e-4);
    f           = base_cost + pen_total;
end