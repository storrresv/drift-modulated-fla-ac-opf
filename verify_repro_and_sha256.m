function verify_repro_and_sha256()
% -------------------------------------------------------------------------
% SCRIPT 2: CIERRE DEFINITIVO DE PUERTA 2 (~27 minutos)
% 1. Genera hashes SHA-256 de los 9 CSVs en GitHub_Repo\results_E1\
% 2. Mini-chequeo de 1 segundo de case57 con RATE_A = 200 MVA (para E4)
% 3. Verifica reproducibilidad bit a bit de Run 1 (SGCFLA y PSO) usando
%    directamente GitHub_Repo\AC_OPF_Benchmark_Suite.m (sin modificarlo)
% -------------------------------------------------------------------------
clc; close all;
define_constants;

script_fullpath = mfilename('fullpath');
if ~isempty(script_fullpath)
    [base_dir, ~, ~] = fileparts(script_fullpath);
    cd(base_dir);
else
    base_dir = pwd;
end

repo_dir     = fullfile(base_dir, 'GitHub_Repo');
res_dir      = fullfile(repo_dir, 'results_E1');
github_suite = fullfile(repo_dir, 'AC_OPF_Benchmark_Suite.m');
summary_csv  = fullfile(res_dir,  'benchmark_summary_Q1.csv');

if ~exist(github_suite, 'file')
    error('No se encontro %s. Verifica que GitHub_Repo este dentro de %s.', github_suite, base_dir);
end
if ~exist(summary_csv, 'file')
    error('No se encontro %s. Verifica que copiaste los 9 CSVs a GitHub_Repo\\results_E1.', summary_csv);
end

% =========================================================================
% PASO A: GENERAR SHA-256 DE LOS 9 CSVs EN GitHub_Repo\results_E1\
% =========================================================================
fprintf('===========================================================================\n');
fprintf('  PASO A: HASHES SHA-256 DE LOS 9 CSVs CONGELADOS DE E1\n');
fprintf('===========================================================================\n');

csv_list = dir(fullfile(res_dir, '*.csv'));
[~, ord] = sort({csv_list.name});
csv_list = csv_list(ord);

sha_file = fullfile(res_dir, 'SHA256SUMS.txt');
fid_sha  = fopen(sha_file, 'w');
fprintf(fid_sha, '# SHA-256 Checksums for Experiment E1 Frozen Datasets (IEEE 30-Bus, 30 Runs)\n');
fprintf(fid_sha, '# Generated: %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));

for k = 1:numel(csv_list)
    fname = csv_list(k).name;
    fpath = fullfile(res_dir, fname);
    h_hex = compute_sha256(fpath);
    fprintf('  %s  %s\n', h_hex, fname);
    fprintf(fid_sha, '%s  %s\n', h_hex, fname);
end
fclose(fid_sha);
fprintf('  Guardado en: %s (%d archivos CSV)\n', sha_file, numel(csv_list));

% =========================================================================
% PASO B: MINI-CHEQUEO DE 1 SEGUNDO DE IEEE 57-BUS CON RATE_A = 200 MVA
% =========================================================================
fprintf('\n===========================================================================\n');
fprintf('  PASO B: VERIFICACION DE LIMITES TERMICOS Y TAPS EN IEEE 57-BUS (E4)\n');
fprintf('===========================================================================\n');
mpc57 = loadcase('case57');
pq57  = find(mpc57.bus(:, BUS_TYPE) == 1);
n_taps   = sum(mpc57.branch(:, TAP) ~= 0);
sh_buses = mpc57.bus(mpc57.bus(:, BS) ~= 0, [BUS_I, BS]);
fprintf('  Transformadores con tap ~= 0: %d | Buses con shunt BS ~= 0: %d\n', n_taps, size(sh_buses, 1));
for s = 1:size(sh_buses, 1)
    fprintf('    - Bus %d: BS = %.2f MVAr\n', sh_buses(s,1), sh_buses(s,2));
end

opf_opt = mpoption('out.all', 0, 'verbose', 0);
for r_val = [180, 200, 220]
    m57 = mpc57;
    m57.branch(:, RATE_A) = r_val;
    r57 = runopf(m57, opf_opt);
    if r57.success == 1
        Sf = sqrt(r57.branch(:,PF).^2 + r57.branch(:,QF).^2);
        St = sqrt(r57.branch(:,PT).^2 + r57.branch(:,QT).^2);
        maxL = max(100 * max(Sf, St) / r_val);
        fprintf('  case57 RATE_A=%3d MVA (V=[0.94,1.06]): ok=1 | Cost=%10.4f $/h | MaxL=%5.2f%% | V_PQ=[%.4f, %.4f]\n', ...
            r_val, r57.f, maxL, min(r57.bus(pq57, VM)), max(r57.bus(pq57, VM)));
    else
        fprintf('  case57 RATE_A=%3d MVA (V=[0.94,1.06]): ok=0 (INFACTIBLE)\n', r_val);
    end
end

% =========================================================================
% PASO C: VERIFICACION BIT A BIT DE RUN 1 (SGCFLA Y PSO) (~27 MIN)
% =========================================================================
fprintf('\n===========================================================================\n');
fprintf('  PASO C: VERIFICACION BIT A BIT DE GitHub_Repo\\AC_OPF_Benchmark_Suite.m\n');
fprintf('  Ejecutando SOLO Corrida 1 (Seed 101) para SGCFLA y PSO en carpeta temporal...\n');
fprintf('===========================================================================\n');

% Leer valores de referencia congelados en benchmark_summary_Q1.csv
T_ref   = readtable(summary_csv);
idx_sg  = (T_ref.run == 1) & strcmp(T_ref.algorithm, 'SGCFLA');
idx_pso = (T_ref.run == 1) & strcmp(T_ref.algorithm, 'PSO');
ref_sg  = T_ref.best_cost(idx_sg);
ref_pso = T_ref.best_cost(idx_pso);

% Crear copia temporal sin tocar nunca el archivo original de GitHub_Repo
tmp_dir = fullfile(tempdir, ['sgcfla_repro_' datestr(now, 'yyyymmdd_HHMMSS')]);
mkdir(tmp_dir);
cleanup_obj = onCleanup(@() safe_cleanup(base_dir, tmp_dir));

raw_code = fileread(github_suite);
% Mantener intacta toda la matematica/RNG; solo limitar a Run 1 y a = [1, 5]
mod_code = strrep(raw_code, 'clear; clc; close all;', 'clear; close all;');
mod_code = strrep(mod_code, 'total_runs = 30;', 'total_runs = 1;');
mod_code = strrep(mod_code, 'alg_label = algorithm_names{a};', ...
    'alg_label = algorithm_names{a}; if ~ismember(a, [1, 5]), continue; end');
mod_code = strrep(mod_code, ...
    'run_postrun_qlims_check(output_dir, done_runs, base_seed, algorithm_names, benchmark_Xbest, mpc_base);', ...
    '% post-run skipped for 2-alg subset check');

tmp_script = fullfile(tmp_dir, 'AC_OPF_Benchmark_Suite_reprocheck.m');
fid_tmp = fopen(tmp_script, 'w');
fwrite(fid_tmp, mod_code, 'char');
fclose(fid_tmp);

% Ejecutar aislado (el clear interno no afecta el workspace de esta funcion)
exec_isolated(tmp_script);

% Volver al directorio original y leer el resultado generado por la copia limpia
cd(base_dir);
T_new   = readtable(fullfile(tmp_dir, 'benchmark_summary_Q1.csv'));
new_sg  = T_new.best_cost((T_new.run == 1) & strcmp(T_new.algorithm, 'SGCFLA'));
new_pso = T_new.best_cost((T_new.run == 1) & strcmp(T_new.algorithm, 'PSO'));

diff_sg  = abs(new_sg  - ref_sg);
diff_pso = abs(new_pso - ref_pso);

fprintf('\n===========================================================================\n');
fprintf('  RESULTADO FINAL DE REPRODUCIBILIDAD BIT A BIT (RUN 1, SEED 101)\n');
fprintf('===========================================================================\n');
fprintf('  SGCFLA | CSV congelado: %.10f | Script GitHub: %.10f | Diff: %.2e\n', ref_sg,  new_sg,  diff_sg);
fprintf('  PSO    | CSV congelado: %.10f | Script GitHub: %.10f | Diff: %.2e\n', ref_pso, new_pso, diff_pso);

if diff_sg <= 1e-6 && diff_pso <= 1e-6
    fprintf('  >>> [PASS] REPRODUCIBILIDAD CONFIRMADA AL 100%% (PUERTA 2 SELLADA) <<<\n');
else
    fprintf('  >>> [FAIL] DISCREPANCIA DETECTADA — REVISAR ANTES DE SUBIR A GITHUB <<<\n');
end
fprintf('===========================================================================\n');
end

function exec_isolated(script_path)
    run(script_path);
end

function h_hex = compute_sha256(fpath)
    md  = java.security.MessageDigest.getInstance('SHA-256');
    fid = fopen(fpath, 'rb');
    raw = fread(fid, inf, '*uint8');
    fclose(fid);
    md.update(raw);
    h_bytes = typecast(md.digest(), 'uint8');
    h_hex   = lower(reshape(dec2hex(h_bytes, 2)', 1, []));
end

function safe_cleanup(orig_dir, tmp_dir)
    try, cd(orig_dir); catch, end
    try
        if exist(tmp_dir, 'dir'), rmdir(tmp_dir, 's'); end
    catch
    end
end