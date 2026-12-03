function varargout = DMI_GUI()
% DMI_GUI  graphical front end for the 2H DMI reconstruction (DMI_runRecon)
%
%   1. choose the DMI raw data (.dat, required), optionally the 1H field-map
%      raw data (.dat) and the 1H anatomical DICOM (one file, several files
%      or a folder -> pick a series)
%   2. adjust reconstruction parameters
%   3. Run -> results window (raw echoes, field map, species maps, overlay)
%
% Needs MATLAB R2019b or newer with the Image Processing Toolbox (DICOM).
% The code folder 'Reconstruction' must sit next to this file.
%
% Jie Xiang, Yale MRRC

root = fileparts(mfilename('fullpath'));
setupPaths(root);
d = DMI_runRecon('defaults');
anatFiles = {};
lastDir = fullfile(root, 'Exams');
if ~isfolder(lastDir), lastDir = root; end

fig = uifigure('Name', 'DMI reconstruction', 'Position', [100 80 1180 760]);
main = uigridlayout(fig, [3 1], 'RowHeight', {170, '1x', 44});

%% ---------------- data selection ----------------
pD = uipanel(main, 'Title', 'Data');
gD = uigridlayout(pD, [4 4], 'ColumnWidth', {190, '1x', 90, 90}, 'RowHeight', {28, 28, 28, 28});
uilabel(gD, 'Text', 'DMI raw data (.dat)  *required', 'FontWeight', 'bold');
edDMI = uieditfield(gD, 'text');
uibutton(gD, 'Text', 'Browse...', 'ButtonPushedFcn', @(~,~) pickDat(edDMI, true));
uilabel(gD, 'Text', '');

uilabel(gD, 'Text', 'Field map raw data (.dat)');
edFM = uieditfield(gD, 'text', 'Tooltip', 'optional: 1H multi-echo GRE; empty = B0 assumed 0');
uibutton(gD, 'Text', 'Browse...', 'ButtonPushedFcn', @(~,~) pickDat(edFM, false));
uibutton(gD, 'Text', 'Clear', 'ButtonPushedFcn', @(~,~) set(edFM, 'Value', ''));

uilabel(gD, 'Text', '1H anatomical DICOM');
edA = uieditfield(gD, 'text', 'Editable', 'off', 'Tooltip', 'optional: needed for the overlay');
uibutton(gD, 'Text', 'File(s)...', 'ButtonPushedFcn', @(~,~) pickDicomFiles());
gA = uigridlayout(gD, [1 2], 'Padding', [0 0 0 0], 'ColumnSpacing', 4);
uibutton(gA, 'Text', 'Folder...', 'ButtonPushedFcn', @(~,~) pickDicomFolder());
uibutton(gA, 'Text', 'Clear', 'ButtonPushedFcn', @(~,~) setAnat({}));

uilabel(gD, 'Text', 'Save result as (.mat)');
edOut = uieditfield(gD, 'text', 'Tooltip', 'empty = do not save');
uibutton(gD, 'Text', 'Browse...', 'ButtonPushedFcn', @(~,~) pickOut());
uilabel(gD, 'Text', '');

%% ---------------- parameters + log ----------------
mid = uigridlayout(main, [1 2], 'ColumnWidth', {'1.25x', '1x'}, 'Padding', [0 0 0 0]);
tg = uitabgroup(mid);

% --- Recon ---
t = uitab(tg, 'Title', 'Recon');
g = formGrid(t, 9);
rep      = row(g, 1, 'Repetition to reconstruct', uieditfield(g, 'numeric', 'Limits', [1 Inf], 'RoundFractionalValues', 'on'));
sumPhs   = row(g, 2, 'Sum cardiac phases', uicheckbox(g, 'Text', '(uncheck for triggered data: one result per phase)'));
gf = uigridlayout(g, [1 5], 'Padding', [0 0 0 0], 'ColumnWidth', {60, 'fit', 60, 'fit', 60});
fermiOn  = uicheckbox(gf, 'Text', 'on');
uilabel(gf, 'Text', 'cutoff');    fermiC = uieditfield(gf, 'numeric', 'Limits', [0 1]);
uilabel(gf, 'Text', 'steepness'); fermiS = uieditfield(gf, 'numeric', 'Limits', [0 Inf]);
row(g, 3, 'Fermi k-space filter', gf);
gz = uigridlayout(g, [1 6], 'Padding', [0 0 0 0], 'ColumnWidth', {'fit', 50, 'fit', 50, 'fit', 50});
uilabel(gz, 'Text', 'read'); zf1 = uieditfield(gz, 'numeric', 'Limits', [1 8], 'RoundFractionalValues', 'on');
uilabel(gz, 'Text', 'phase'); zf2 = uieditfield(gz, 'numeric', 'Limits', [1 8], 'RoundFractionalValues', 'on');
uilabel(gz, 'Text', 'partition'); zf3 = uieditfield(gz, 'numeric', 'Limits', [1 8], 'RoundFractionalValues', 'on');
row(g, 4, 'Zero-fill factors', gz);
removeOS = row(g, 5, 'Remove 2x readout oversampling', uicheckbox(g, 'Text', ''));
prewhite = row(g, 6, 'Noise pre-whitening', uicheckbox(g, 'Text', ''));
coilComb = row(g, 7, 'Coil combination', uidropdown(g, 'Items', {'walsh', 'toolbox'}));
sensSm   = row(g, 8, 'Walsh neighbourhood (pixels)', uieditfield(g, 'numeric', 'Limits', [0 50], 'RoundFractionalValues', 'on'));
usePSD   = row(g, 9, 'PSD denoising (psd_denoise)', uicheckbox(g, 'Text', ''));

% --- Field map ---
t = uitab(tg, 'Title', 'Field map');
g = formGrid(t, 6);
fmMethod = row(g, 1, 'Method', uidropdown(g, 'Items', {'auto', 'phasediff', 'dixon'}));
fmEch    = row(g, 2, 'Echoes used (e.g. 1 2; empty = all)', uieditfield(g, 'text'));
fmSmooth = row(g, 3, 'Phase-difference smoothing (pixels)', uieditfield(g, 'numeric', 'Limits', [0 50]));
fmMask   = row(g, 4, 'Magnitude mask (x 99th percentile)', uieditfield(g, 'numeric', 'Limits', [0 1]));
fmCoh    = row(g, 5, 'Phase coherence threshold', uieditfield(g, 'numeric', 'Limits', [0 1]));
fmSlMode = row(g, 6, 'Single-slice map on multi-slice DMI', uidropdown(g, 'Items', {'nearest DMI slice only', 'copy to all DMI slices'}));

% --- Species fit ---
t = uitab(tg, 'Title', 'Species fit');
g = uigridlayout(t, [10 2], 'ColumnWidth', {230, '1x'}, 'RowHeight', [repmat({26}, 1, 8), {'1x', 28}]);
fitMethod = row(g, 1, 'Fit model', uidropdown(g, 'Items', {'bssfp', 'gre', 'toolbox'}));
ppmC      = row(g, 2, 'Carrier frequency (ppm)', uieditfield(g, 'numeric'));
edTR      = row(g, 3, 'bSSFP TR (ms; empty = from header)', uieditfield(g, 'text'));
edFlip    = row(g, 4, 'Flip angle (deg; 60 = our coil calibration; empty = header)', uieditfield(g, 'text'));
gi = uigridlayout(g, [1 3], 'Padding', [0 0 0 0], 'ColumnWidth', {120, 70, 'fit'});
ivMode = uidropdown(gi, 'Items', {'from field map', 'fixed'});
ivHz   = uieditfield(gi, 'numeric', 'Limits', [0 Inf]); uilabel(gi, 'Text', 'Hz');
ivMode.ValueChangedFcn = @(~,~) set(ivHz, 'Enable', onOff(strcmp(ivMode.Value, 'fixed')));
row(g, 5, 'Intravoxel B0 SD', gi);
edRef     = row(g, 6, 'Residual 2H B0 search [start step stop] Hz', uieditfield(g, 'text', 'Tooltip', 'empty = trust 1H map'));
minProf   = row(g, 7, 'Report profile below', uieditfield(g, 'numeric', 'Limits', [0 1]));
t2c       = row(g, 8, 'T2* correction (toolbox only)', uicheckbox(g, 'Text', ''));
tbl = uitable(g, 'ColumnName', {'name', 'ppm', 'T1 [s]', 'T2 [s]'}, ...
              'ColumnEditable', true(1, 4), 'ColumnFormat', {'char', 'numeric', 'numeric', 'numeric'});
tbl.Layout.Row = 9; tbl.Layout.Column = [1 2];
gb = uigridlayout(g, [1 3], 'Padding', [0 0 0 0], 'ColumnWidth', {110, 110, '1x'});
gb.Layout.Row = 10; gb.Layout.Column = [1 2];
uibutton(gb, 'Text', 'Add species', 'ButtonPushedFcn', @(~,~) set(tbl, 'Data', [tbl.Data; {'new', 0, 0.3, 0.03}]));
uibutton(gb, 'Text', 'Remove last', 'ButtonPushedFcn', @(~,~) removeSpecies());
uilabel(gb, 'Text', '  2H T1/T2: approx. (De Feyter 2018), verify', 'FontAngle', 'italic');

% --- Geometry / overlay ---
t = uitab(tg, 'Title', 'Geometry / overlay');
g = formGrid(t, 3);
gs = uigridlayout(g, [1 6], 'Padding', [0 0 0 0], 'ColumnWidth', {'fit', 55, 'fit', 55, 'fit', 55});
uilabel(gs, 'Text', 'R'); sg1 = uidropdown(gs, 'Items', {'+1', '-1'});
uilabel(gs, 'Text', 'P'); sg2 = uidropdown(gs, 'Items', {'+1', '-1'});
uilabel(gs, 'Text', 'S'); sg3 = uidropdown(gs, 'Items', {'+1', '-1'});
row(g, 1, 'Array index direction vs physical', gs);
ovScale = row(g, 2, 'Overlay color max (x max)', uieditfield(g, 'numeric', 'Limits', [0.01 10]));
ovThr   = row(g, 3, 'Overlay transparent below (fraction)', uieditfield(g, 'numeric', 'Limits', [0 1]));

% --- log ---
pL = uipanel(mid, 'Title', 'Log');
gL = uigridlayout(pL, [1 1], 'Padding', [2 2 2 2]);
txLog = uitextarea(gL, 'Editable', 'off', 'FontName', 'Consolas', 'FontSize', 11, 'Value', {''});

%% ---------------- buttons ----------------
gB = uigridlayout(main, [1 7], 'Padding', [0 0 0 0], 'ColumnWidth', {110, 110, 110, '1x', 140, 130, 180});
sessionRes = {};                 % results of this session (for Compare scans)
uibutton(gB, 'Text', 'Load settings...', 'ButtonPushedFcn', @(~,~) loadSettings());
uibutton(gB, 'Text', 'Save settings...', 'ButtonPushedFcn', @(~,~) saveSettings());
uibutton(gB, 'Text', 'Reset defaults',   'ButtonPushedFcn', @(~,~) setCfg(d));
uilabel(gB, 'Text', '');
uibutton(gB, 'Text', 'Compare scans...', 'ButtonPushedFcn', @(~,~) compareScans(), ...
         'Tooltip', 'overlays of several scans side by side, sorted by scan time, with an ROI time course');
uibutton(gB, 'Text', 'Open result...', 'ButtonPushedFcn', @(~,~) openResult());
btnRun = uibutton(gB, 'Text', 'Run reconstruction', 'FontWeight', 'bold', ...
                  'BackgroundColor', [0.30 0.60 0.30], 'FontColor', [1 1 1], ...
                  'ButtonPushedFcn', @(~,~) run());

setCfg(d);
logMsg('Ready. Code root: %s', root);
if nargout > 0, varargout{1} = fig; end

%% =================================================================
    function pickDat(ed, isDMI)
        [f, p] = uigetfile({'*.dat', 'Siemens twix (*.dat)'; '*', 'All files'}, 'Raw data', startDir(ed.Value));
        figure(fig);
        if isequal(f, 0), return; end
        ed.Value = fullfile(p, f); lastDir = p;
        if isDMI && isempty(edOut.Value)
            edOut.Value = fullfile(p, 'DMI_result.mat');
        end
    end

    function pickDicomFiles()
        [f, p] = uigetfile({'*', 'DICOM (any file)'}, '1H DICOM file(s) of one series', lastDir, 'MultiSelect', 'on');
        figure(fig);
        if isequal(f, 0), return; end
        if ischar(f), f = {f}; end
        lastDir = p;
        setAnat(fullfile(p, f));
    end

    function pickDicomFolder()
        p = uigetdir(lastDir, 'Folder with 1H DICOM files');
        figure(fig);
        if isequal(p, 0), return; end
        lastDir = p;
        L = dir(fullfile(p, '**', '*')); L = L(~[L.isdir]);   % incl. sub-folders
        if isempty(L), uialert(fig, 'No files in this folder.', '1H DICOM'); return; end
        dlg = uiprogressdlg(fig, 'Title', 'Reading DICOM headers', 'Message', p);
        uid = {}; desc = {}; files = {};
        for i = 1:numel(L)
            dlg.Value = i/numel(L);
            fn = fullfile(L(i).folder, L(i).name);
            try
                info = dicominfo(fn);
            catch
                continue
            end
            u = getField(info, 'SeriesInstanceUID', fn);
            k = find(strcmp(uid, u), 1);
            if isempty(k)
                uid{end+1} = u; files{end+1} = {}; %#ok<AGROW>
                desc{end+1} = sprintf('#%d  %s', getField(info, 'SeriesNumber', 0), ...
                                      getField(info, 'SeriesDescription', '')); %#ok<AGROW>
                k = numel(uid);
            end
            files{k}{end+1} = fn; %#ok<AGROW>
        end
        close(dlg);
        if isempty(uid), uialert(fig, 'No readable DICOM files in this folder.', '1H DICOM'); return; end
        if numel(uid) == 1
            sel = 1;
        else
            items = cellfun(@(s, f) sprintf('%s   (%d images)', s, numel(f)), desc, files, 'uni', 0);
            [sel, ok] = listdlg('ListString', items, 'SelectionMode', 'single', ...
                                'Name', '1H series', 'PromptString', 'Select the 1H series:', 'ListSize', [460 300]);
            figure(fig);
            if ~ok, return; end
        end
        setAnat(files{sel});
    end

    function setAnat(files)
        anatFiles = files;
        if isempty(files), edA.Value = '';
        elseif numel(files) == 1, edA.Value = files{1};
        else, edA.Value = sprintf('%d files in %s', numel(files), fileparts(files{1}));
        end
    end

    function pickOut()
        [f, p] = uiputfile('*.mat', 'Save result as', startDir(edOut.Value));
        figure(fig);
        if isequal(f, 0), return; end
        edOut.Value = fullfile(p, f);
    end

    function s = startDir(v)
        s = lastDir;
        if ~isempty(v) && isfolder(fileparts(v)), s = fileparts(v); end
    end

    function removeSpecies()
        if size(tbl.Data, 1) > 1, tbl.Data = tbl.Data(1:end-1, :); end
    end

%% ---------------- cfg <-> controls ----------------
    function setCfg(c)
        rep.Value = c.rep; sumPhs.Value = c.sumPhs;
        fermiOn.Value = ~isempty(c.fermi);
        if ~isempty(c.fermi), fermiC.Value = c.fermi(1); fermiS.Value = c.fermi(2);
        else, fermiC.Value = d.fermi(1); fermiS.Value = d.fermi(2); end
        zf1.Value = c.zf(1); zf2.Value = c.zf(2); zf3.Value = c.zf(3);
        removeOS.Value = c.removeOS; prewhite.Value = c.prewhiten;
        coilComb.Value = c.coilComb; sensSm.Value = c.sensSmooth; usePSD.Value = c.usePSD;
        fmMethod.Value = c.fmMethod; fmEch.Value = num2str(c.fmEchoes);
        fmSmooth.Value = c.fmSmooth; fmMask.Value = c.fmMaskFrac; fmCoh.Value = c.fmCoherence;
        if strcmp(c.fmSliceMode, 'copy'), fmSlMode.Value = fmSlMode.Items{2}; else, fmSlMode.Value = fmSlMode.Items{1}; end
        fitMethod.Value = c.fitMethod; ppmC.Value = c.ppmCarrier;
        edTR.Value = num2str(c.TR*1e3); edFlip.Value = num2str(c.flip);
        if ischar(c.intravoxel), ivMode.Value = 'from field map'; ivHz.Value = 0; ivHz.Enable = 'off';
        else, ivMode.Value = 'fixed'; ivHz.Value = c.intravoxel; ivHz.Enable = 'on'; end
        edRef.Value = num2str(c.b0Refine); minProf.Value = c.minProfile; t2c.Value = logical(c.T2starCorr);
        tbl.Data = c.species;
        s = {'+1', '-1'};
        sg1.Value = s{1 + (c.signs(1) < 0)}; sg2.Value = s{1 + (c.signs(2) < 0)}; sg3.Value = s{1 + (c.signs(3) < 0)};
        ovScale.Value = c.ovScale; ovThr.Value = c.ovThresh;
        if isfield(c, 'dmiFile') && ~isempty(c.dmiFile), edDMI.Value = c.dmiFile; end
        if isfield(c, 'fmFile'), edFM.Value = c.fmFile; end
        if isfield(c, 'outFile') && ~isempty(c.outFile), edOut.Value = c.outFile; end
        if isfield(c, 'anatFile')
            a = c.anatFile; if ischar(a), a = {a}; end
            setAnat(a(~cellfun(@isempty, a)));
        end
    end

    function c = getCfg()
        c = d;
        c.dmiFile = strtrim(edDMI.Value); c.fmFile = strtrim(edFM.Value);
        c.anatFile = anatFiles; c.outFile = strtrim(edOut.Value);
        c.rep = rep.Value; c.sumPhs = sumPhs.Value;
        if fermiOn.Value, c.fermi = [fermiC.Value fermiS.Value]; else, c.fermi = []; end
        c.zf = [zf1.Value zf2.Value zf3.Value];
        c.removeOS = removeOS.Value; c.prewhiten = prewhite.Value;
        c.coilComb = coilComb.Value; c.sensSmooth = sensSm.Value; c.usePSD = usePSD.Value;
        c.fmMethod = fmMethod.Value; c.fmEchoes = parseVec(fmEch.Value, 'Field map echoes');
        c.fmSmooth = fmSmooth.Value; c.fmMaskFrac = fmMask.Value; c.fmCoherence = fmCoh.Value;
        if strcmp(fmSlMode.Value, fmSlMode.Items{2}), c.fmSliceMode = 'copy'; else, c.fmSliceMode = 'nearest'; end
        c.fitMethod = fitMethod.Value; c.ppmCarrier = ppmC.Value;
        c.TR = parseVec(edTR.Value, 'TR') * 1e-3; c.flip = parseVec(edFlip.Value, 'Flip angle');
        if isempty(c.TR), c.TR = []; end
        if strcmp(ivMode.Value, 'fixed'), c.intravoxel = ivHz.Value; else, c.intravoxel = 'fieldmap'; end
        c.b0Refine = parseVec(edRef.Value, 'B0 search');
        if ~isempty(c.b0Refine) && numel(c.b0Refine) ~= 3, error('B0 search needs 3 numbers: start step stop'); end
        c.minProfile = minProf.Value; c.T2starCorr = double(t2c.Value);
        sp = tbl.Data;
        if isempty(sp), error('At least one species is needed'); end
        for i = 1:size(sp, 1)
            for j = 2:4
                if ischar(sp{i,j}), sp{i,j} = str2double(sp{i,j}); end
                if ~isfinite(sp{i,j}), error('Species table row %d: invalid number', i); end
            end
        end
        c.species = sp;
        c.signs = [str2double(sg1.Value) str2double(sg2.Value) str2double(sg3.Value)];
        c.ovScale = ovScale.Value; c.ovThresh = ovThr.Value;
    end

    function v = parseVec(s, what)
        s = strtrim(s);
        if isempty(s) || strcmp(s, '[]'), v = []; return; end
        v = str2num(s); %#ok<ST2NM>
        if isempty(v) || ~isnumeric(v), error('%s: cannot read "%s" as numbers', what, s); end
    end

    function loadSettings()
        [f, p] = uigetfile('*.mat', 'Load settings', lastDir);
        figure(fig);
        if isequal(f, 0), return; end
        S = load(fullfile(p, f));
        if isfield(S, 'cfg'), setCfg(fillMissing(S.cfg)); logMsg('Settings loaded from %s', f);
        elseif isfield(S, 'res'), setCfg(fillMissing(S.res.cfg)); logMsg('Settings loaded from %s', f);
        else, uialert(fig, 'File contains no ''cfg''.', 'Load settings');
        end
    end

    function c = fillMissing(c)
        fn = fieldnames(d);
        for i = 1:numel(fn), if ~isfield(c, fn{i}), c.(fn{i}) = d.(fn{i}); end, end
    end

    function saveSettings()
        try, cfg = getCfg(); catch err, uialert(fig, err.message, 'Settings'); return; end %#ok<NASGU>
        [f, p] = uiputfile('*.mat', 'Save settings', fullfile(lastDir, 'DMI_settings.mat'));
        figure(fig);
        if isequal(f, 0), return; end
        save(fullfile(p, f), 'cfg');
        logMsg('Settings saved to %s', fullfile(p, f));
    end

    function openResult()
        [f, p] = uigetfile('*.mat', 'DMI result', lastDir);
        figure(fig);
        if isequal(f, 0), return; end
        try
            DMI_viewer(fullfile(p, f));
        catch err
            uialert(fig, err.message, 'Open result');
        end
    end

    function compareScans()
        % results with a 1H overlay from this session + any saved result files
        try
            DMI_compare(sessionRes);
        catch err
            uialert(fig, err.message, 'Compare scans');
        end
    end

%% ---------------- run ----------------
    function run()
        try
            cfg = getCfg();
        catch err
            uialert(fig, err.message, 'Parameters'); return
        end
        if isempty(cfg.dmiFile) || ~isfile(cfg.dmiFile)
            uialert(fig, 'Please select the DMI raw data (.dat).', 'Missing input'); return
        end
        if ~isempty(cfg.fmFile) && ~isfile(cfg.fmFile)
            uialert(fig, 'Field map file not found.', 'Missing input'); return
        end
        if any(strcmp(cfg.fitMethod, {'bssfp', 'gre'})) && strcmp(cfg.coilComb, 'toolbox')
            uialert(fig, 'Fit model bssfp/gre needs coil combination = walsh.', 'Parameters'); return
        end
        if strcmp(cfg.fmMethod, 'dixon') || strcmp(cfg.fitMethod, 'toolbox')
            if isempty(which('fw_i2cm0c_3pluspoint_tsaojiang'))
                uialert(fig, 'ISMRM fat-water toolbox not found on the path.', 'Missing code'); return
            end
        end
        btnRun.Enable = 'off';
        txLog.Value = {''};
        logMsg('=== Run started %s ===', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
        dlg = uiprogressdlg(fig, 'Title', 'DMI reconstruction', 'Message', 'Starting ...');
        t0 = tic;
        try
            res = DMI_runRecon(cfg, @(s) logMsg('%s', s), @(f, m) prog(dlg, f, m));
            logMsg('=== Finished in %.0f s ===', toc(t0));
            res.log = txLog.Value;
            if ~isempty(cfg.outFile)   % store the log with the result
                try, save(cfg.outFile, 'res', '-append'); catch, end
            end
            close(dlg);
            if res.overlay.used   % keep only what the compare window needs
                sessionRes{end+1} = struct('cfg', res.cfg, 'f0', res.f0, 'names', {res.names}, 'overlay', res.overlay, 'scan', res.scan);
            end
            try
                DMI_viewer(res);
            catch err
                logMsg('ERROR opening the result window: %s', err.message);
                uialert(fig, err.message, 'Result window');
            end
        catch err
            if isvalid(dlg), close(dlg); end
            logMsg('ERROR: %s', err.message);
            for i = 1:numel(err.stack)
                logMsg('   in %s (line %d)', err.stack(i).name, err.stack(i).line);
            end
            uialert(fig, err.message, 'Reconstruction failed');
        end
        btnRun.Enable = 'on';
    end

    function prog(dlg, f, m)
        if isvalid(dlg), dlg.Value = min(max(f, 0), 1); dlg.Message = m; end
        drawnow
    end

    function logMsg(varargin)
        s = sprintf(varargin{:});
        v = txLog.Value; if numel(v) == 1 && isempty(v{1}), v = {}; end
        txLog.Value = [v; strsplit(s, newline).'];
        try, scroll(txLog, 'bottom'); catch, end
        drawnow limitrate
    end
end

%% =================================================================
function g = formGrid(parent, n)
g = uigridlayout(parent, [n+1 2], 'ColumnWidth', {250, '1x'}, 'RowHeight', [repmat({26}, 1, n), {'1x'}]);
end

function comp = row(g, r, label, comp)
l = uilabel(g, 'Text', label); l.Layout.Row = r; l.Layout.Column = 1;
comp.Layout.Row = r; comp.Layout.Column = 2;
end

function s = onOff(tf)
if tf, s = 'on'; else, s = 'off'; end
end

function v = getField(s, f, default)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = default; end
end

function setupPaths(root)
rec = fullfile(root, 'Reconstruction');
if ~isfolder(rec)
    warning('DMI_GUI: folder %s not found; make sure mapVBVD, bssfp_signal and the fat-water toolbox are on the path', rec);
    return
end
tb = fullfile(rec, 'fwtoolbox_v1_code');
if isfolder(tb)
    p = strsplit(genpath(tb), pathsep);
    p = p(~cellfun(@isempty, p) & ~contains(p, '__MACOSX'));
    addpath(p{:});
end
addpath(fullfile(rec, 'utils', 'mapVBVD'));
addpath(fullfile(rec, 'utils', 'jie_xiang'));    % last = highest priority (fft2c etc.)
end
