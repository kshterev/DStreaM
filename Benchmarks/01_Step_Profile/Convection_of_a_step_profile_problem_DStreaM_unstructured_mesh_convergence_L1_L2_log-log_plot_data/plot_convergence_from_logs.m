% SPDX-License-Identifier: MIT
% Copyright (c) 2025 Kiril St. Shterev
% Reference: https://doi.org/10.3390/math14030389
function plot_convergence_from_logs(config)
% plot_convergence_from_logs
% Parse log files (possibly in different folders) and make log-log L1/L2 plots.
%
% Requirements: MATLAB R2016b+ for dir('**/*') (you have R2020b -> OK).
%
% Usage:
%   cfg = struct();
%   cfg.ui_globs  = { 'C:\data\UI\**\log_UI_Common_1e-8_run_*' };
%   cfg.ut_globs  = { 'C:\data\UT\**\log_UT_Common_1e-8_run_*' };
%   cfg.tvd_globs = { 'C:\data\TVD\**\log_e-8_run_*' };
%   cfg.invert_x  = true;
%   cfg.outdir    = 'plots';
%   plot_convergence_from_logs(cfg);
%
% Example:
% cfg = struct();
% cfg.ui_globs  = { '../Convection_of_a_step_profile_problem_DStreaM_mesh_convergence_L1_L2_log-log_plot_data/log_UT_Common_1e-8_no_area' };
% cfg.ut_globs  = { 'log_UT_Common_1e-8_no_area' };
% cfg.tvd_globs = { 'Convection_of_a_step_profile_problem_TVD_mesh_convergence_L1_L2_log-log_plot_data/log_e-8_no_area' };
% cfg.invert_x  = true;
% cfg.outdir    = '';
% plot_convergence_from_logs(cfg);
%
% Notes:
% - If your files contain '...' (truncated Command Window text), parsing will fail.
%   Use raw logs written by your solver.

if nargin < 1
    config = struct();
end
if ~isfield(config,'ui_globs');  config.ui_globs = {};  end
if ~isfield(config,'ut_globs');  config.ut_globs = {};  end
if ~isfield(config,'tvd_globs'); config.tvd_globs = {}; end
if ~isfield(config,'invert_x');  config.invert_x = true; end
if ~isfield(config,'outdir');    config.outdir = 'plots'; end

if ~exist(config.outdir,'dir'); mkdir(config.outdir); end

% Regex components
re_float = '[0-9]*\.?[0-9]+(?:[eE][+\-]?\d+)?';

% UI: range=R, L1 L2 Linf ... hx=... or Nx=...
re_ui = ['^\s*range\s*=\s*(\d+)\s*,\s*(' re_float ')\s+(' re_float ')\s+(' re_float ').*?(?:\bhx\s*=\s*(' re_float ')|\bNx\s*=\s*(\d+)).*?\bIter\s*='];
% UT: rC_R.Nx_Nx.Ny_Ny ... L1 L2 Linf ... hx=... or Nx=...
re_ut = ['^\s*rC[_=]?(\d+)\.Nx_(\d+)\.Ny_(\d+).*?(' re_float ')\s+(' re_float ')\s+(' re_float ').*?(?:\bhx\s*=\s*(' re_float ')|\bNx\s*=\s*(\d+)).*?\bIter\s*='];
% TVD: Scheme L1 L2 Linf ... hx=... or Nx=...
re_tvd = ['^\s*([A-Za-z][A-Za-z0-9_\-]*)\s+(' re_float ')\s+(' re_float ')\s+(' re_float ').*?(?:\bhx\s*=\s*(' re_float ')|\bNx\s*=\s*(\d+)).*?\bIter\s*='];

% fallback h: last float before ", Iter ="
re_h_fallback = ['(' re_float ')\s*,\s*Iter\s*='];

% storage: method -> containers.Map(h->values)
L1 = containers.Map('KeyType','char','ValueType','any');
L2 = containers.Map('KeyType','char','ValueType','any');

% helper: add value
    function addval(store, method, h, val)
        if ~(isfinite(h) && h>0 && isfinite(val))
            return
        end
        if ~isKey(store, method)
            store(method) = containers.Map('KeyType','double','ValueType','any');
        end
        hm = store(method);
        if ~isKey(hm, h)
            hm(h) = val;
        else
            hm(h) = [hm(h), val];
        end
        store(method) = hm;
    end

% helper: parse one file
    function parse_file(filename, kind)
        txt = fileread(filename);
        lines = regexp(txt, '\r\n|\n|\r', 'split');
        for iL = 1:numel(lines)
            line = lines{iL};
            if contains(line,'...')
                continue; % truncated line
            end

            if strcmp(kind,'ui')
                tok = regexp(line, re_ui, 'tokens', 'once');
                if isempty(tok); continue; end
                R = str2double(tok{1});
                l1 = str2double(tok{2});
                l2 = str2double(tok{3});
                hx = tok{5};
                Nx = tok{6};
                h = NaN;
                if ~isempty(hx); h = str2double(hx); end
                if ~isfinite(h) && ~isempty(Nx)
                    Nxi = str2double(Nx);
                    if Nxi>1; h = 1/(Nxi-1); end
                end
                if ~isfinite(h)
                    tf = regexp(line, re_h_fallback, 'tokens', 'once');
                    if ~isempty(tf); h = str2double(tf{1}); end
                end
                method = sprintf('DStreaM R%d', R);
                addval(L1, method, h, l1);
                addval(L2, method, h, l2);

            elseif strcmp(kind,'ut')
                tok = regexp(line, re_ut, 'tokens', 'once');
                if isempty(tok); continue; end
                R = str2double(tok{1});
                l1 = str2double(tok{4});
                l2 = str2double(tok{5});
                hx = tok{7};
                Nx = tok{8};
                h = NaN;
                if ~isempty(hx); h = str2double(hx); end
                if ~isfinite(h) && ~isempty(Nx)
                    Nxi = str2double(Nx);
                    if Nxi>1; h = 1/(Nxi-1); end
                end
                if ~isfinite(h)
                    tf = regexp(line, re_h_fallback, 'tokens', 'once');
                    if ~isempty(tf); h = str2double(tf{1}); end
                end
                method = sprintf('DStreaM R%d (U)', R);
                addval(L1, method, h, l1);
                addval(L2, method, h, l2);

            else % tvd
                tok = regexp(line, re_tvd, 'tokens', 'once');
                if isempty(tok); continue; end
                scheme = tok{1};
                l1 = str2double(tok{2});
                l2 = str2double(tok{3});
                hx = tok{5};
                Nx = tok{6};
                h = NaN;
                if ~isempty(hx); h = str2double(hx); end
                if ~isfinite(h) && ~isempty(Nx)
                    Nxi = str2double(Nx);
                    if Nxi>1; h = 1/(Nxi-1); end
                end
                if ~isfinite(h)
                    tf = regexp(line, re_h_fallback, 'tokens', 'once');
                    if ~isempty(tf); h = str2double(tf{1}); end
                end
                addval(L1, scheme, h, l1);
                addval(L2, scheme, h, l2);
            end
        end
    end

% collect files for each glob (supports **)
    function files = files_from_globs(globs)
        files = {};
        for ig = 1:numel(globs)
            g = globs{ig};
            % dir accepts ** in MATLAB; but dir needs folder pattern, not absolute file glob sometimes.
            d = dir(g);
            for k = 1:numel(d)
                if ~d(k).isdir
                    files{end+1} = fullfile(d(k).folder, d(k).name); %#ok<AGROW>
                end
            end
        end
        files = unique(files);
    end

ui_files = files_from_globs(config.ui_globs);
ut_files = files_from_globs(config.ut_globs);
tvd_files = files_from_globs(config.tvd_globs);

for i = 1:numel(ui_files); parse_file(ui_files{i}, 'ui'); end
for i = 1:numel(ut_files); parse_file(ut_files{i}, 'ut'); end
for i = 1:numel(tvd_files); parse_file(tvd_files{i}, 'tvd'); end

if L2.Count == 0
    error('No data parsed. If your logs contain "...", use raw logs written by the solver.');
end

% Convert to median curves and plot
plot_one(L1, fullfile(config.outdir, 'convergence_L1.png'), 'L1 error');
plot_one(L2, fullfile(config.outdir, 'convergence_L2.png'), 'L2 error');

fprintf('Saved plots in folder: %s\n', config.outdir);

    function plot_one(store, outpng, ylab)
        figure; hold on; grid on;
        keysM = store.keys;
        for ik = 1:numel(keysM)
            method = keysM{ik};
            hm = store(method);
            hs = sort(cell2mat(hm.keys), 'descend'); % coarse->fine
            Es = zeros(size(hs));
            for j = 1:numel(hs)
                vals = hm(hs(j));
                Es(j) = median(vals);
            end
            loglog(hs, Es, '-o', 'LineWidth', 1.6, 'DisplayName', method);
        end
        if config.invert_x
            set(gca,'XDir','reverse');
        end
        xlabel('Mesh size h');
        ylabel(ylab);
        title(['Convergence: ' ylab ' vs h']);
        legend('Location','best','NumColumns',2);
        set(gcf,'Color','w');
        exportgraphics(gcf, outpng, 'Resolution', 300);
        close(gcf);
    end

end
