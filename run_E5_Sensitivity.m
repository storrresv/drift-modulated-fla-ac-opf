% =========================================================================
% Experiment E5: One-Factor-at-a-Time (OFAT) Sensitivity Analysis on SGCFLA
% Manuscript: "A Drift-Modulated Fick's Law Algorithm for AC Optimal Power
%              Flow under Valve-Point Loading Effects"
% Author:      Santiago Fabricio Torres Vacacela (ORCID: 0009-0002-3413-3461)
% Environment: MATLAB R2018a (9.4) + MATPOWER 8.1 (3-clause BSD Licence)
% Licence:     3-clause BSD Licence
%
% Amended Pre-Registered Design (CHANGELOG.md 2026-11-25):
%   System: IEEE 30-Bus (283.40 MW / 126.20 MVAr), VPL active, V in [0.95, 1.05],
%           case30 RATE_A active. Algorithm: SGCFLA only (alg_id = 1).
%   Seeds:  Reuses E1 Runs 1-10 -> OBL seed = 100 + r (101..110),
%           SGCFLA stream = 100 + 1000*r + 1 (exact match to E1).
%   Configs (executed in fallback-priority order):
%     1) Lam_0.1x  : N=50,  T_max=400, lam1=1e4, lam2=1e6 (20,050 alg + 100 OBL = 20,150 FE)
%     2) Lam_10x   : N=50,  T_max=400, lam1=1e6, lam2=1e8 (20,050 alg + 100 OBL = 20,150 FE)
%     3) N30_T667  : N=30,  T_max=667, lam1=1e5, lam2=1e7 (20,040 alg +  60 OBL = 20,100 FE)
%     4) N100_T199 : N=100, T_max=199, lam1=1e5, lam2=1e7 (20,000 alg + 200 OBL = 20,200 FE)
%     5) Tmax_200  : N=50,  T_max=200, lam1=1e5, lam2=1e7 (10,050 alg + 100 OBL = 10,150 FE)
% =========================================================================
clear; clc; close all;

% >>> CONTROL SWITCH <<<
%   run_mode = 0 -> ISOLATED SMOKE TEST (1 run, T_max=2, writes to results_E5_SMOKETEST_TMP)
%   run_mode = 1 -> PRODUCTION RUN E5   (10 runs, full T_max, writes to results_E5)
run_mode = 1;

% 0. Enforce Working Directory and Output Folder Isolation
script_fullpath = mfilename('fullpath');
if ~isempty(script_fullpath)
    [script_dir, ~, ~] = fileparts(script_fullpath);
    cd(script_dir);
else
    script_dir = pwd;
end

if run_mode == 0
    out_dir = fullfile(script_dir, 'results_E5_SMOKETEST_TMP');
    n_runs  = 1;
    mode_tag = 'ISOLATED SMOKE TEST (T_max = 2, n = 1)';
elseif run_mode == 1
    out_dir = fullfile(script_dir, 'results_E5');
    n_runs  = 10;
    mode_tag = 'PRODUCTION RUN (Full Budget, n = 10)';
else
    error('Invalid run_mode. Set run_mode = 0 (smoke test) or run_mode = 1 (production).');
end

if ~exist(out_dir, 'dir'), mkdir(out_dir); end
test_fid = fopen(fullfile(out_dir, 'write_permission_check.tmp'), 'w');
if test_fid == -1
    error('Cannot write to output directory: %s', out_dir);
else
    fclose(test_fid);
    delete(fullfile(out_dir, 'write_permission_check.tmp'));
end
fprintf('E5 output directory verified (%s): %s\n', mode_tag, out_dir);

% 1. Network and Generator Parameters (Exact Match to E1)
base_seed    = 100;
alg_id       = 1; % SGCFLA stream index in E1: base_seed + 1000*r + 1
dim          = 11;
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
mpc_base.P_min_limits      = P_min_limits;
mpc_base.P_max_limits      = P_max_limits;
mpc_base.cost_coeffs       = cost_coeffs;

pf_options = mpoption('out.all', 0, 'verbose', 0, ...
    'pf.tol', 1e-8, 'pf.nr.max_it', 10, 'pf.enforce_q_lims', 0);

V_min = 0.95 * ones(1, 6);
V_max = 1.05 * ones(1, 6);
lower_bound = [P_min_limits(2:6), V_min];
upper_bound = [P_max_limits(2:6), V_max];

% 2. Five E5 Configurations (Ordered by Pre-Registered Priority)
cfg_names  = {'Lam_0.1x', 'Lam_10x', 'N30_T667', 'N100_T199', 'Tmax_200'};
cfg_N      = [50,          50,        30,         100,         50];
cfg_T_prod = [400,         400,       667,        199,         200];
cfg_lam1   = [1e4,         1e6,       1e5,        1e5,         1e5];
cfg_lam2   = [1e6,         1e8,       1e7,        1e7,         1e7];
cfg_pair   = {'paired',    'paired',  'unpaired', 'unpaired',  'paired'};
num_cfgs   = numel(cfg_names);

if run_mode == 0
    cfg_T_eff = 2 * ones(1, num_cfgs);
else
    cfg_T_eff = cfg_T_prod;
end

% Pre-Flight Budget Audit Table
fprintf('\n%s\n', repmat('=', 1, 86));
fprintf('  EXPERIMENT E5 (OFAT SENSITIVITY ON SGCFLA) | %s\n', mode_tag);
fprintf('  Reused E1 Seeds: OBL = %d..%d | Alg Stream = %d+1000*r+%d\n', ...
    base_seed+1, base_seed+n_runs, base_seed, alg_id);
fprintf('%s\n', repmat('-', 1, 86));
fprintf('  %-10s | %4s | %5s | %8s | %8s | %9s | %6s | %9s | %-8s\n', ...
    'Config', 'N', 'Tprod', 'lam1', 'lam2', 'ProdAlgFE', 'OBL_FE', 'ProdTotFE', 'TestType');
fprintf('%s\n', repmat('-', 1, 86));
for c = 1:num_cfgs
    p_alg = cfg_N(c) + cfg_N(c) * cfg_T_prod(c);
    p_obl = 2 * cfg_N(c);
    fprintf('  %-10s | %4d | %5d | %8.0e | %8.0e | %9d | %6d | %9d | %-8s\n', ...
        cfg_names{c}, cfg_N(c), cfg_T_prod(c), cfg_lam1(c), cfg_lam2(c), ...
        p_alg, p_obl, p_alg + p_obl, cfg_pair{c});
end
fprintf('%s\n\n', repmat('=', 1, 86));

% Assert exact pre-registered production FE counts before running
assert(cfg_N(1) + cfg_N(1)*cfg_T_prod(1) == 20050, 'FE mismatch in Lam_0.1x');
assert(cfg_N(2) + cfg_N(2)*cfg_T_prod(2) == 20050, 'FE mismatch in Lam_10x');
assert(cfg_N(3) + cfg_N(3)*cfg_T_prod(3) == 20040, 'FE mismatch in N30_T667');
assert(cfg_N(4) + cfg_N(4)*cfg_T_prod(4) == 20000, 'FE mismatch in N100_T199');
assert(cfg_N(5) + cfg_N(5)*cfg_T_prod(5) == 10050, 'FE mismatch in Tmax_200');

% 3. Storage Allocation or Disk Checkpoint Resume
mat_file = fullfile(out_dir, 'E5_checkpoint.mat');
if exist(mat_file, 'file') && run_mode == 1
    load(mat_file, 'res_best_cost', 'res_std_cost', 'res_fuel', 'res_maxviol', ...
        'res_feasible', 'res_diverged', 'res_iterconv', 'res_times', ...
        'res_fe_alg', 'res_fe_obl', 'res_Xbest', 'res_curves', 'done_mask');
    fprintf('Resuming E5 from disk checkpoint (%d / %d config-runs completed).\n', ...
        sum(done_mask(:)), numel(done_mask));
else
    res_best_cost = zeros(num_cfgs, n_runs);
    res_std_cost  = zeros(num_cfgs, n_runs);
    res_fuel      = zeros(num_cfgs, n_runs);
    res_maxviol   = zeros(num_cfgs, n_runs);
    res_feasible  = zeros(num_cfgs, n_runs);
    res_diverged  = zeros(num_cfgs, n_runs);
    res_iterconv  = zeros(num_cfgs, n_runs);
    res_times     = zeros(num_cfgs, n_runs);
    res_fe_alg    = zeros(num_cfgs, n_runs);
    res_fe_obl    = zeros(num_cfgs, n_runs);
    res_Xbest     = zeros(num_cfgs, n_runs, dim);
    res_curves    = cell(num_cfgs, 1);
    for c = 1:num_cfgs
        res_curves{c} = zeros(n_runs, cfg_T_eff(c));
    end
    done_mask = false(num_cfgs, n_runs);
end

% 4. Main Execution Loop (Outer = Priority Config, Inner = Runs 1..n_runs)
for c = 1:num_cfgs
    N_cur   = cfg_N(c);
    T_cur   = cfg_T_eff(c);
    lam1    = cfg_lam1(c);
    lam2    = cfg_lam2(c);
    c_label = cfg_names{c};

    fprintf('\n%s\n', repmat('=', 1, 78));
    fprintf('  [%d/%d] CONFIG: %-10s | N=%d | T_max=%d | lam1=%.0e | lam2=%.0e\n', ...
        c, num_cfgs, c_label, N_cur, T_cur, lam1, lam2);
    fprintf('%s\n', repmat('=', 1, 78));

    for r = 1:n_runs
        if done_mask(c, r)
            fprintf('  Run %02d/%02d (Seed %d) already in checkpoint — skipped.\n', ...
                r, n_runs, base_seed + r);
            continue;
        end

        seed_obl = base_seed + r;
        seed_alg = base_seed + 1000 * r + alg_id;

        % Shared OBL Initial Pool (exact same construction as E1)
        rng(seed_obl, 'twister');
        X_init_random = rand(N_cur, dim) .* (upper_bound - lower_bound) + lower_bound;
        X_init_opp    = lower_bound + upper_bound - X_init_random;
        X_obl_pool    = [X_init_random; X_init_opp];

        fitness_obl = zeros(2 * N_cur, 1);
        for i = 1:(2 * N_cur)
            fitness_obl(i) = evaluate_fitness_E5(X_obl_pool(i,:), mpc_base, pf_options, lam1, lam2);
        end
        fe_obl_count = 2 * N_cur;
        [~, sort_idx] = sort(fitness_obl);
        X_shared = X_obl_pool(sort_idx(1:N_cur), :);

        % Run SGCFLA with exact E1 stream
        fprintf('  Run %02d/%02d | OBL=%d | AlgSeed=%d | Progress: %3d%%', ...
            r, n_runs, seed_obl, seed_alg, 0);
        rng(seed_alg, 'twister');
        t_start = tic;
        [c_val, x_val, conv_val, it_val, fe_alg_count] = optimise_SGCFLA_E5( ...
            X_shared, mpc_base, pf_options, lower_bound, upper_bound, T_cur, N_cur, dim, lam1, lam2);
        elapsed_s = toc(t_start);

        % Exact FE accounting check
        assert(fe_alg_count == N_cur + N_cur * T_cur, ...
            'Algorithm FE count mismatch in %s run %d!', c_label, r);
        assert(fe_obl_count == 2 * N_cur, ...
            'OBL FE count mismatch in %s run %d!', c_label, r);

        % Evaluate final metrics under both config penalty and standard E1 barrier (1e5, 1e7)
        [f_cfg, fuel_val, mv_val, feas_val, div_val] = evaluate_fitness_E5(x_val, mpc_base, pf_options, lam1, lam2);
        [f_std, ~, ~, ~, ~] = evaluate_fitness_E5(x_val, mpc_base, pf_options, 1e5, 1e7);

        res_best_cost(c, r) = f_cfg;
        res_std_cost(c, r)  = f_std;
        res_fuel(c, r)      = fuel_val;
        res_maxviol(c, r)   = mv_val;
        res_feasible(c, r)  = feas_val;
        res_diverged(c, r)  = div_val;
        res_iterconv(c, r)  = it_val;
        res_times(c, r)     = elapsed_s;
        res_fe_alg(c, r)    = fe_alg_count;
        res_fe_obl(c, r)    = fe_obl_count;
        res_Xbest(c, r, :)  = x_val;
        res_curves{c}(r, :) = conv_val';
        done_mask(c, r)     = true;

        fprintf(' | Cost: %8.4f | Viol: %.2e | Feas: %d | FE: %d+%d | Time: %6.1fs\n', ...
            f_cfg, mv_val, feas_val, fe_alg_count, fe_obl_count, elapsed_s);

        % Persist checkpoint after every completed run
        save(mat_file, 'res_best_cost', 'res_std_cost', 'res_fuel', 'res_maxviol', ...
            'res_feasible', 'res_diverged', 'res_iterconv', 'res_times', ...
            'res_fe_alg', 'res_fe_obl', 'res_Xbest', 'res_curves', 'done_mask', ...
            'cfg_names', 'cfg_N', 'cfg_T_eff', 'cfg_T_prod', 'cfg_lam1', 'cfg_lam2', ...
            'base_seed', 'alg_id', 'n_runs', 'run_mode');
    end
end

% 5. Export Frozen CSV Datasets
% 5a. E5_summary.csv
summary_csv = fullfile(out_dir, 'E5_summary.csv');
fid = fopen(summary_csv, 'w');
fprintf(fid, 'config,N,T_max,lam1,lam2,run,seed_obl,seed_alg,best_cost_cfg,best_cost_std,fuel_cost,max_viol,feasible,diverged,iter_conv,fe_alg,fe_obl,fe_total,time_sec\n');
for c = 1:num_cfgs
    for r = 1:n_runs
        fprintf(fid, '%s,%d,%d,%.0e,%.0e,%d,%d,%d,%.6f,%.6f,%.6f,%.6e,%d,%d,%d,%d,%d,%d,%.4f\n', ...
            cfg_names{c}, cfg_N(c), cfg_T_eff(c), cfg_lam1(c), cfg_lam2(c), ...
            r, base_seed + r, base_seed + 1000*r + alg_id, ...
            res_best_cost(c,r), res_std_cost(c,r), res_fuel(c,r), res_maxviol(c,r), ...
            res_feasible(c,r), res_diverged(c,r), res_iterconv(c,r), ...
            res_fe_alg(c,r), res_fe_obl(c,r), res_fe_alg(c,r) + res_fe_obl(c,r), ...
            res_times(c,r));
    end
end
fclose(fid);

% 5b. E5_convergence.csv (long format to handle distinct T_max cleanly)
conv_csv = fullfile(out_dir, 'E5_convergence.csv');
fid = fopen(conv_csv, 'w');
fprintf(fid, 'config,iteration,median,q25,q75\n');
for c = 1:num_cfgs
    Cmat = res_curves{c};
    for t = 1:cfg_T_eff(c)
        [q25, q50, q75] = calc_quartiles(Cmat(:, t));
        fprintf(fid, '%s,%d,%.6f,%.6f,%.6f\n', cfg_names{c}, t, q50, q25, q75);
    end
end
fclose(fid);

% 5c. Independent Post-Run Verification (pf.enforce_q_lims = 1)
postrun_csv = fullfile(out_dir, 'E5_postrun_qlims_verification.csv');
pv_idx   = find(mpc_base.bus(:, BUS_TYPE) == 2);
gen_rows = arrayfun(@(b) find(mpc_base.bus(:, BUS_I) == b, 1), mpc_base.gen(:, GEN_BUS));
pf_q0 = mpoption('out.all', 0, 'verbose', 0, 'pf.tol', 1e-8, 'pf.nr.max_it', 10, 'pf.enforce_q_lims', 0);
pf_q1 = mpoption('out.all', 0, 'verbose', 0, 'pf.tol', 1e-8, 'pf.nr.max_it', 10, 'pf.enforce_q_lims', 1);

fid = fopen(postrun_csv, 'w');
fprintf(fid, 'config,run,seed_obl,converged_q1,pv_to_pq_count,max_viol_q0,max_viol_q1,feasible_q0,feasible_q1,max_vg_dev_pu,fuel_q0,fuel_q1\n');

q1_conv_cnt  = zeros(num_cfgs, 1);
q0_feas_cnt  = zeros(num_cfgs, 1);
q1_feas_cnt  = zeros(num_cfgs, 1);
q1_pv2pq_tot = zeros(num_cfgs, 1);
q1_maxv_feas = zeros(num_cfgs, 1);
q1_maxvg_dev = zeros(num_cfgs, 1);

for c = 1:num_cfgs
    for r = 1:n_runs
        x_vec = squeeze(res_Xbest(c, r, :))';
        [~, fuel0, mv0, feas0, ~] = evaluate_fitness_E5(x_vec, mpc_base, pf_q0, 1e5, 1e7);

        mpc_t = mpc_base;
        mpc_t.gen(2:6, PG) = x_vec(1:5)';
        mpc_t.gen(1:6, VG) = x_vec(6:11)';
        res1 = runpf(mpc_t, pf_q1);
        if res1.success == 1
            pv2pq  = sum(res1.bus(pv_idx, BUS_TYPE) ~= 2);
            vg_dev = max(abs(res1.bus(gen_rows, VM) - x_vec(6:11)'));
            [~, fuel1, mv1, ~, ~] = evaluate_fitness_E5(x_vec, mpc_base, pf_q1, 1e5, 1e7);
            all_v_viol = max([0; (0.95 - res1.bus(:, VM))/0.10; (res1.bus(:, VM) - 1.05)/0.10]);
            mv1   = max(mv1, all_v_viol);
            feas1 = double((mv1 <= 1e-4) && (pv2pq == 0));

            q1_conv_cnt(c)  = q1_conv_cnt(c) + 1;
            q1_pv2pq_tot(c) = q1_pv2pq_tot(c) + pv2pq;
            q1_maxvg_dev(c) = max(q1_maxvg_dev(c), vg_dev);
            if feas1 == 1
                q1_maxv_feas(c) = max(q1_maxv_feas(c), mv1);
            end
        else
            pv2pq = -1; vg_dev = NaN; fuel1 = 1e10; mv1 = 1e10; feas1 = 0;
        end
        q0_feas_cnt(c) = q0_feas_cnt(c) + feas0;
        q1_feas_cnt(c) = q1_feas_cnt(c) + feas1;

        fprintf(fid, '%s,%d,%d,%d,%d,%.6e,%.6e,%d,%d,%.6e,%.6f,%.6f\n', ...
            cfg_names{c}, r, base_seed + r, res1.success, pv2pq, mv0, mv1, ...
            feas0, feas1, vg_dev, fuel0, fuel1);
    end
end
fclose(fid);

% 6. Generate SHA256SUMS.txt
csv_files = {'E5_summary.csv', 'E5_convergence.csv', 'E5_postrun_qlims_verification.csv'};
write_sha256sums(out_dir, csv_files);

% 7. Console Summary Tables
fprintf('\n%s\n', repmat('=', 1, 88));
fprintf('  E5 SENSITIVITY SUMMARY ACROSS %d RUNS (%s)\n', n_runs, mode_tag);
fprintf('%s\n', repmat('=', 1, 88));
fprintf('  %-10s | %8s | %10s | %10s | %9s | %9s | %9s\n', ...
    'Config', 'Feas(%)', 'BestFuel', 'MedFuel', 'IQR_Fuel', 'MedTime(s)', 'AlgFE');
fprintf('  %s\n', repmat('-', 1, 84));
for c = 1:num_cfgs
    f_mask = (res_feasible(c, :) == 1);
    f_rate = 100 * mean(f_mask);
    if any(f_mask)
        fv = res_fuel(c, f_mask);
        [fq25, fq50, fq75] = calc_quartiles(fv);
        f_best = min(fv);
        f_iqr  = fq75 - fq25;
    else
        f_best = NaN; fq50 = NaN; f_iqr = NaN;
    end
    [~, t50, ~] = calc_quartiles(res_times(c, :));
    fprintf('  %-10s | %7.1f%% | %10.4f | %10.4f | %9.4f | %9.2f | %9d\n', ...
        cfg_names{c}, f_rate, f_best, fq50, f_iqr, t50, res_fe_alg(c, 1));
end
fprintf('%s\n', repmat('=', 1, 88));

fprintf('\n%s\n', repmat('=', 1, 88));
fprintf('  E5 POST-RUN VERIFICATION (pf.enforce_q_lims = 1, %d RUNS x %d CONFIGS)\n', n_runs, num_cfgs);
fprintf('%s\n', repmat('=', 1, 88));
fprintf('  %-10s | Conv(q=1) | Feas(q=0) | Feas(q=1) | PV->PQ | MaxViol(q=1,f) | MaxVG_dev\n', 'Config');
fprintf('  %s\n', repmat('-', 1, 84));
for c = 1:num_cfgs
    fprintf('  %-10s |   %2d/%-2d   |   %2d/%-2d   |   %2d/%-2d   |   %3d  |    %.2e    | %.2e\n', ...
        cfg_names{c}, q1_conv_cnt(c), n_runs, q0_feas_cnt(c), n_runs, ...
        q1_feas_cnt(c), n_runs, q1_pv2pq_tot(c), q1_maxv_feas(c), q1_maxvg_dev(c));
end
fprintf('%s\n', repmat('=', 1, 88));

if run_mode == 0
    fprintf('\n[SMOKE TEST PASS] All 5 configs, FE assertions, CSVs, q_lims=1, and SHA256SUMS.txt verified.\n');
    fprintf('Next step: Delete %s and set run_mode = 1 for Friday night production run.\n', out_dir);
else
    fprintf('\nE5 PRODUCTION COMPLETED. All CSVs + SHA256SUMS.txt saved in: %s\n', out_dir);
end


% =========================================================================
% LOCAL FUNCTIONS (EXACT SGCFLA OPERATOR & FITNESS FROM E1)
% =========================================================================

function [best_cost, X_best, curve, iter_best, fe_count] = optimise_SGCFLA_E5( ...
        X, mpc, mpopt, lb, ub, Tmax, N, dim, lam1, lam2)
    fitness  = zeros(N, 1);
    fe_count = 0;
    for i = 1:N
        fitness(i) = evaluate_fitness_E5(X(i,:), mpc, mpopt, lam1, lam2);
        fe_count   = fe_count + 1;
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

            f_new    = evaluate_fitness_E5(X_new, mpc, mpopt, lam1, lam2);
            fe_count = fe_count + 1;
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

function [f, base_cost, max_viol, is_feasible, is_diverged] = evaluate_fitness_E5(X, mpc, mpopt, lam1, lam2)
    define_constants;
    mpc.gen(2:6, PG) = X(1:5)';
    mpc.gen(1:6, VG) = X(6:11)';

    res = runpf(mpc, mpopt);
    if res.success == 0
        f           = 1e10;
        base_cost   = 1e10;
        max_viol    = 1e10;
        is_feasible = 0;
        is_diverged = 1;
        return;
    end
    is_diverged = 0;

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

    pen_total   = lam1 * sum_lin_viol + lam2 * sum_sq_viol;
    max_viol    = max([viol_P1; viol_V; viol_Q; viol_S]);
    is_feasible = double(max_viol <= 1e-4);
    f           = base_cost + pen_total;
end

function [q25, q50, q75] = calc_quartiles(v)
    v = sort(v(:));
    n = numel(v);
    if n == 1
        q25 = v(1); q50 = v(1); q75 = v(1);
        return;
    end
    p = (0:(n-1))' / (n-1);
    q25 = interp1(p, v, 0.25, 'linear');
    q50 = interp1(p, v, 0.50, 'linear');
    q75 = interp1(p, v, 0.75, 'linear');
end

function write_sha256sums(out_dir, file_list)
    md = java.security.MessageDigest.getInstance('SHA-256');
    fid_out = fopen(fullfile(out_dir, 'SHA256SUMS.txt'), 'w');
    for k = 1:numel(file_list)
        fname = file_list{k};
        fpath = fullfile(out_dir, fname);
        if exist(fpath, 'file')
            fid_in = fopen(fpath, 'rb');
            raw = fread(fid_in, inf, '*uint8');
            fclose(fid_in);
            md.reset();
            md.update(raw);
            hash_bytes = typecast(md.digest(), 'uint8');
            hex_str = lower(reshape(dec2hex(hash_bytes, 2).', 1, []));
            fprintf(fid_out, '%s  %s\n', hex_str, fname);
        end
    end
    fclose(fid_out);
end