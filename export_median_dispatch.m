% =========================================================================
% Export Representative Median-Run Physical Dispatch for SGCFLA (E1)
% Extracts the real SGCFLA run closest to the feasible median (837.9390 $/h):
%   Run 23 (seed = 123, lower-median rank 15/30, fuel cost 837.9199 $/h)
% Independently verifies feasibility under pf.enforce_q_lims = 1 and writes
% results_E1/median_dispatch.csv without modifying any frozen E1 CSV file.
% =========================================================================
clear; clc;

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
e1_dir = fullfile(script_dir, 'results_E1');

% Locate E1 checkpoint
cand1 = fullfile(e1_dir, 'SGCFLA_Q1_checkpoint.mat');
cand2 = fullfile(script_dir, 'SGCFLA_Q1_checkpoint.mat');
if exist(cand1, 'file')
    mat_path = cand1;
elseif exist(cand2, 'file')
    mat_path = cand2;
else
    [f, p] = uigetfile('*.mat', 'Select SGCFLA_Q1_checkpoint.mat from E1');
    if isequal(f, 0), error('Cancelled: SGCFLA_Q1_checkpoint.mat not selected.'); end
    mat_path = fullfile(p, f);
end
fprintf('Loading E1 checkpoint: %s\n', mat_path);
S = load(mat_path, 'benchmark_Xbest', 'benchmark_fuel', 'benchmark_feasible');

% Identify SGCFLA (col 1) run closest to the median feasible fuel cost
sgc_fuel = S.benchmark_fuel(:, 1);
sgc_feas = S.benchmark_feasible(:, 1);
assert(all(sgc_feas == 1), 'Expected all 30 SGCFLA E1 runs to be feasible.');

med_fuel = median(sgc_fuel);
[~, sort_idx] = sort(sgc_fuel);
run_med  = sort_idx(15); % Lower-median rank 15/30 (Run 23, seed 123, 837.9199 $/h)
seed_med = 100 + run_med;
x_vec    = S.benchmark_Xbest(run_med, :, 1);
fprintf('Selected representative median run: Run %d (seed %d) | Fuel = %.6f $/h (Median = \%.6f $/h)\n', ...
    run_med, seed_med, sgc_fuel(run_med), med_fuel);

% Reconstruct exact E1 IEEE 30-bus model
define_constants;
P_min_limits = [50,  20,  15,  10,  10,  12];
P_max_limits = [200, 80,  50,  35,  30,  40];
cost_coeffs  = [
    0.00375,  2.00,  0,  18.0,  0.037;
    0.01750,  1.75,  0,  16.0,  0.038;
    0.06250,  1.00,  0,  14.0,  0.040;
    0.00834,  3.25,  0,  12.0,  0.045;
    0.02500,  3.00,  0,  13.0,  0.042;
    0.02500,  3.00,  0,  13.5,  0.041];

mpc = loadcase('case_ieee30');
mpc_ref = loadcase('case30');
mpc.branch(:, RATE_A) = mpc_ref.branch(:, RATE_A);
mpc.gen(:, PMIN) = P_min_limits';
mpc.gen(:, PMAX) = P_max_limits';

mpc.gen(2:6, PG) = x_vec(1:5)';
mpc.gen(1:6, VG) = x_vec(6:11)';

% Independent AC power flow verification with active Q limits
pf_q1 = mpoption('out.all', 0, 'verbose', 0, ...
    'pf.tol', 1e-8, 'pf.nr.max_it', 10, 'pf.enforce_q_lims', 1);
pv_idx   = find(mpc.bus(:, BUS_TYPE) == 2);
gen_rows = arrayfun(@(b) find(mpc.bus(:, BUS_I) == b, 1), mpc.gen(:, GEN_BUS));

res = runpf(mpc, pf_q1);
assert(res.success == 1, 'AC power flow did not converge!');
pv2pq  = sum(res.bus(pv_idx, BUS_TYPE) ~= 2);
vg_dev = max(abs(res.bus(gen_rows, VM) - x_vec(6:11)'));

% Compute per-unit VPL fuel costs and verify all limits
Pg = res.gen(:, PG);
Qg = res.gen(:, QG);
Vg = res.bus(gen_rows, VM);
gen_buses = res.gen(:, GEN_BUS);
Qmin = res.gen(:, QMIN);
Qmax = res.gen(:, QMAX);

unit_costs = zeros(6, 1);
for k = 1:6
    a_c = cost_coeffs(k,1); b_c = cost_coeffs(k,2); c_c = cost_coeffs(k,3);
    d_c = cost_coeffs(k,4); e_c = cost_coeffs(k,5);
    unit_costs(k) = a_c*Pg(k)^2 + b_c*Pg(k) + c_c + abs(d_c*sin(e_c*(P_min_limits(k) - Pg(k))));
end
tot_cost = sum(unit_costs);
tot_PD   = sum(res.bus(:, PD));
tot_QD   = sum(res.bus(:, QD));
tot_PG   = sum(Pg);
tot_QG   = sum(Qg);
losses   = tot_PG - tot_PD;

Sf = sqrt(res.branch(:, PF).^2 + res.branch(:, QF).^2);
St = sqrt(res.branch(:, PT).^2 + res.branch(:, QT).^2);
max_load_pct = max(100 * max(Sf, St) ./ mpc.branch(:, RATE_A));
v_pq = res.bus(res.bus(:, BUS_TYPE) == 1, VM);

fprintf('Verification (pf.enforce_q_lims = 1): Conv=%d | PV->PQ=%d | MaxVG_dev=%.2e\n', ...
    res.success, pv2pq, vg_dev);
fprintf('Total Fuel = %.4f $/h | Losses = %.4f MW | Max Branch Load = %.2f%% | PQ V = [%.4f, %.4f] p.u.\n', ...
    tot_cost, losses, max_load_pct, min(v_pq), max(v_pq));
assert(pv2pq == 0, 'Unexpected PV->PQ conversion in median dispatch!');
assert(abs(tot_cost - sgc_fuel(run_med)) < 1e-4, 'Cost mismatch vs E1 summary!');

% Write results_E1/median_dispatch.csv matching best_dispatch.csv schema
out_csv = fullfile(e1_dir, 'median_dispatch.csv');
fid = fopen(out_csv, 'w');
fprintf(fid, 'gen,bus,PG_MW,PGmin_MW,PGmax_MW,QG_MVAr,QGmin_MVAr,QGmax_MVAr,VG_pu,cost_dh\n');
for k = 1:6
    fprintf(fid, 'G%d,%d,%.4f,%.2f,%.2f,%.4f,%.2f,%.2f,%.4f,%.4f\n', ...
        k, gen_buses(k), Pg(k), P_min_limits(k), P_max_limits(k), ...
        Qg(k), Qmin(k), Qmax(k), Vg(k), unit_costs(k));
end
fprintf(fid, 'TOTAL,,%.4f,,,%.4f,,,,%.4f\n', tot_PG, tot_QG, tot_cost);
fprintf(fid, 'DEMAND,,%.4f,,,%.4f,,,,\n', tot_PD, tot_QD);
fprintf(fid, 'LOSSES,,%.4f,,,,,,,\n', losses);
fclose(fid);

% Print SHA-256 checksum
md = java.security.MessageDigest.getInstance('SHA-256');
fid_in = fopen(out_csv, 'rb'); raw = fread(fid_in, inf, '*uint8'); fclose(fid_in);
md.update(raw);
hex_str = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2).', 1, []));
fprintf('[OK] Saved: %s\n', out_csv);
fprintf('SHA-256: %s  median_dispatch.csv\n', hex_str);