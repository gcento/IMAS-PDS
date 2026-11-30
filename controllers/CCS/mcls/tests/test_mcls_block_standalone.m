function test_mcls_block_standalone(repo)
% Test of the MCLS block script with the mode table of the case ip_story_mockup (no Simulink).
%
% The block script controllers/CCS/mcls/third_party/MCLS.m (chart_150 of the pcssp-iter library, modified in 4 lines
% for R2025b code generation, see PROVENANCE.md there; the MCLS block of the choice MCLS_on of the Variant Subsystem
% MCLS in controllers/CCS/pcssp_controller_and_ps.slx) is called as a plain MATLAB function (its persistent
% iactualmode reset with `clear MCLS`) over pulse time t = 150:0.1:160 s (the model feeds the MCLS
% Clock + t_start = pulse time), for the committed mode table of the case ip_story_mockup, loaded with
% controllers/CCS/mcls/mcls_load_table.m:
%   story       cases/input/psc/ip_story_mockup/mcls_table.yaml: Ipl_est (PCS frame) along the nominal ramp-down knots
%               (150.017598 s 14.581 MA, 155.417598 s 13.473 MA, extended linearly), ForceControlMode 0, then the last
%               row for 157 <= t < 159 s, then 0 again. The expected mode sequence comes from the table itself
%               (expected_modes: the transition rule of MCLS.m lines 19-23, 28, 56-62, 141-153, for a table without
%               enabling conditions whose modes list themselves first in NextEnabledModes; rows = MCM number + 1 since
%               2026-11-27, mcls_load_table.m): the starting row (MCM5 flattop_gaps, windows 20-218.1 s / 5-16 MA)
%               throughout, the forced last row (MCM6 no_shape) from 157 s, still forced after the force returns to 0 (it
%               lists only itself); VS/Ip/Shape/SCIpScaling of each tick = the table row of the expected mode. A note line prints,
%               for the record, the Ip-window and Ipmin tests of mode 1 for an IMAS-signed Ip (-15 MA, the sign the
%               MCLS would get without the PCS-frame conversion Ipl = ip_sign*ip of controller_input_preprocess.m):
%               it documents why the MCLS needs Ip in the PCS frame (printed only, not checked).
%
%   test_mcls_block_standalone(repo)
%     repo      repository root (default: four levels above this file, controllers/CCS/mcls/tests)
% Needs pyyaml in the MATLAB pyenv (mcls_load_table reads YAML through Python), e.g. the controller actor's
% ($EBROOTPCS/muscle3_venv/bin/python of the module PCS/2026.08-pds, workflows/lib/local_programs.ymmsl).
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(repo), repo = fullfile(here, '..', '..', '..', '..'); end
mcls_dir = fullfile(repo, 'controllers', 'CCS', 'mcls');
addpath(mcls_dir, fullfile(mcls_dir, 'third_party'));
fprintf('MCLS script %s\n', which('MCLS'));
diary_dir = tempname; mkdir(diary_dir);
nfail = 0;
% ------------------------------------------------------------------ part 1: the script as a function
tv = 150:0.1:160;
% story (case ip_story_mockup)
Sx = table_struct(fullfile(repo, 'cases', 'input', 'psc', 'ip_story_mockup', 'mcls_table.yaml'), fullfile(diary_dir, 'story_diary.txt'));
% the IMAS-sign case, shown for the record (printed, not checked): with Ipl_est = -15 MA the Ip-window test of mode 1
% fails, and alarm 2 (Ipl_est < Ipmin) would fire if it were enabled
fprintf('  note: with Ipl_est = -15 MA, Ip0intervals test of the starting row %d (MCLS.m:61) is %d; Ipmin test (:66) would be alarm 2 = %d\n', ...
    Sx.StartingMode, -15e6 >= Sx.MCMode(Sx.StartingMode).Ip0intervals, -15e6 < Sx.MCMode(Sx.StartingMode).Ipmin);
clear MCLS
M = Sx.MCMode;
ipl = interp1([150.017598 155.417598], [14.581e6 13.473e6], tv, 'linear', 'extrap');
force = zeros(size(tv)); force(tv >= 157 - 1e-9 & tv < 159 - 1e-9) = numel(M);
out = run_script(Sx, tv, ipl, force);
exp_cmi = expected_modes(M, Sx.StartingMode, tv, ipl, force);
bad = out.cmi ~= exp_cmi;
if any(bad)
    fprintf('  FAIL story: ControlModeIndex differs at t = %s (expected %s, got %s)\n', mat2str(tv(bad)), mat2str(exp_cmi(bad)), mat2str(out.cmi(bad)));
    nfail = nfail + 1;
else
    ch = [true diff(exp_cmi) ~= 0];
    fprintf('  OK   story: modes %s at t = %s s\n', mat2str(exp_cmi(ch)), mat2str(tv(ch)));
end
tab = [[M.VSControlMode]' [M.IpControlMode]' [M.ShapeIpControlMode]' [M.SCIpScaling]'];   % one row per mode
got = [out.vs; out.ip; out.shape; out.scip]';
wantt = tab(exp_cmi, :);
if any(got(:) ~= wantt(:))
    fprintf('  FAIL story: VS/Ip/Shape/SCIpScaling do not follow the mode table\n'); nfail = nfail + 1;
else
    fprintf('  OK   story: VS/Ip/Shape/SCIpScaling follow the table %s\n', mat2str(tab));
end
fprintf('RESULT %s (%d failure(s))\n', pick(nfail == 0, 'OK', 'FAIL'), nfail);
if nfail > 0, error('test_mcls_block_standalone: %d failure(s)', nfail); end
end

function T = table_struct(yml, diaryfile)
% the four Parameter data of the block from a mode-table YAML (mcls_load_table.m)
[T.MCMode, T.StartingMode, T.NAlarms, T.NEnablingConditions, T.info] = mcls_load_table(yml, '', diaryfile);
fprintf('table %s: %d mode(s) [%s]\n', yml, numel(T.MCMode), strjoin(strtrim(T.info.MCModeNames), ', '));
end

function cmi = expected_modes(M, m, tv, ipl, force)
% mode per tick from the table: a non-zero force sets the mode; then, among the modes of NextEnabledModes whose time and
% Ip windows hold at this tick, the first listed wins; none holding: the mode stays (MCLS.m lines 19-23, 56-62, 136,
% 141-153; the enabling conditions do not enter TransitionMatrix, line 136)
assert(all(arrayfun(@(j) M(j).NextEnabledModes(1) == j, 1:numel(M))), 'expected_modes: every mode must list itself first in NextEnabledModes');
cmi = zeros(size(tv));
for k = 1:numel(tv)
    if round(force(k)) ~= 0, m = round(force(k)); end
    nx = M(m).NextEnabledModes(M(m).NextEnabledModes > 0);
    ok = arrayfun(@(j) tv(k) >= M(j).time0intervals && tv(k) <= M(j).time0intervalf && ipl(k) >= M(j).Ip0intervals && ipl(k) <= M(j).Ip0intervalf, nx);
    if any(ok), m = nx(find(ok, 1)); end
    cmi(k) = m;
end
end

function out = run_script(T, tv, ipl, force)
% call MCLS.m (chart_150, 33 arguments) with neutral inputs as the wrapper feeds them (tv = pulse time)
n = numel(tv);
out = struct('cmi', zeros(1, n), 'vs', zeros(1, n), 'ip', zeros(1, n), 'shape', zeros(1, n), 'scip', zeros(1, n), ...
    'alarms', false(T.NAlarms, n), 'actions', zeros(5, n));
for k = 1:n
    [cmi, shape, ip, vs, scip, ~, ~, ~, kick, ~, hl, lh, fwhlp, esd, alarms, ~] = MCLS(tv(k), ...
        zeros(11, 1), 0, 0, ipl(k), 6.2, 0.25, 0, 0.9, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, zeros(11, 1), force(k), ...
        T.MCMode, T.StartingMode, T.NAlarms, T.NEnablingConditions, 0, 0, 0, 0, 0, 0, 0);
    out.cmi(k) = cmi; out.vs(k) = vs; out.ip(k) = ip; out.shape(k) = shape; out.scip(k) = scip;
    out.alarms(:, k) = alarms(:); out.actions(:, k) = [kick; hl; lh; fwhlp; esd];
end
end

function s = pick(c, a, b)
if c, s = a; else, s = b; end
end
