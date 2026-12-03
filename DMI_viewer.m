function fig = DMI_viewer(res)
% fig = DMI_viewer(res)
% Interactive display of a DMI_runRecon result (or a saved DMI result .mat
% that contains 'res'):
%   raw echoes | ROI | field map | species maps | 1H overlay | log
% Sliders (or the < > buttons) step through slices; for triggered data with
% separate cardiac phases a phase slider sits on top of the window. An ROI
% drawn in the ROI tab masks the field map, species maps and overlay, and
% gives ROI statistics.
%
% Jie Xiang, Yale MRRC

if nargin < 1
    [fnm, pth] = uigetfile('*.mat', 'DMI result file');
    if isequal(fnm, 0), fig = []; return; end
    res = fullfile(pth, fnm);
end
if ischar(res) || isstring(res)
    Sx = load(res, 'res');
    if ~isfield(Sx, 'res'), error('%s does not contain a ''res'' variable (made by DMI_GUI / DMI_runRecon)', res); end
    res = Sx.res;
end

szE = size(res.imgEcho); szE(end+1:5) = 1;
Nr = szE(1); Np = szE(2); Nz = szE(3); Ne = szE(4); nPh = szE(5);
nS   = numel(res.maps);
hasP = ~isempty(res.profile);
hasOv = isfield(res, 'overlay') && res.overlay.used;
% scan time / centre frequency (older results: read the raw data header)
if ~isfield(res, 'scan') || isempty(res.scan)
    res.scan = struct('text', sprintf('f0 = %.6f MHz (scan time: re-run the reconstruction)', res.f0/1e6), 'start', NaN);
    try, if isfile(res.cfg.dmiFile), res.scan = DMI_scanInfo(res.cfg.dmiFile); end, catch, end
end
if res.fm.used && ~isfield(res.fm, 'scan')
    res.fm.scan = struct('text', '', 'start', NaN);
    try, if isfile(res.cfg.fmFile), res.fm.scan = DMI_scanInfo(res.cfg.fmFile); end, catch, end
end

% start on the DMI slice nearest to the 1H plane (if known)
z0 = ceil(Nz/2);
if hasOv && isfield(res.overlay, 'kz'), z0 = min(max(round(res.overlay.kz), 1), Nz); end
if res.fm.used && isfield(res.fm, 'dmiSlices') && numel(res.fm.dmiSlices) == 1, z0 = res.fm.dmiSlices; end

[~, nm] = fileparts(res.cfg.dmiFile);
fig = uifigure('Name', ['DMI result - ', nm], 'Position', [80 60 1400 860]);
fig.AutoResizeChildren = 'off';
fig.CloseRequestFcn = @(~,~) closeViewer();
topH = 44 * (nPh > 1);
tg = uitabgroup(fig, 'Position', [0 0 1400 860-topH]);

% ---- shared state ----
ph      = 1;                    % current cardiac phase
roi     = true(Nr, Np, Nz);     % display mask on the DMI grid
roiOn   = false;
profOn  = false;
profThr = res.cfg.minProfile;
refreshers = {};                % called whenever the mask or phase changes
panels  = {};                   % DMI-grid image panels (see addPanel)

if nPh > 1
    pTop = uipanel(fig, 'Position', [0 860-topH 1400 topH], 'BorderType', 'none');
    gTop = uigridlayout(pTop, [1 1], 'Padding', [10 4 10 4]);
    sliceSlider(gTop, 1, 1, nPh, 'cardiac phase', @setPhase, 1);
end
fig.SizeChangedFcn = @(~,~) relayout();

echoTab();
roiTab();
fieldmapTab();
speciesTab();
if hasOv, overlayTab(); end
modelTab();
if isfield(res, 'log') && ~isempty(res.log)
    tLog = uitab(tg, 'Title', 'Log');
    gLog = uigridlayout(tLog, [1 1]);
    uitextarea(gLog, 'Value', res.log, 'Editable', 'off', 'FontName', 'Consolas');
end
fig.UserData = struct('setROI', @setROIext, 'setPhase', @setPhase);   % for scripts
refreshAll();

    function relayout()
        w = fig.Position(3); h = fig.Position(4);
        tg.Position = [0 0 w h-topH];
        if nPh > 1, pTop.Position = [0 h-topH w topH]; end
    end

    function closeViewer()
        % an unfinished drawpolygon/drawfreehand keeps MATLAB waiting -> delete it first
        try, delete(findall(fig, '-isa', 'images.roi.ROI')); catch, end
        delete(fig);
    end

    function setROIext(mask)
        roi = logical(mask); roiOn = true; refreshAll();
    end

    function setPhase(p)
        ph = p; refreshAll();
    end

%% ------------------------------------------------------------------
    function M = smask(s)
        % mask for species s: ROI and (optionally) bSSFP profile threshold
        M = roi;
        if profOn && hasP, M = M & res.profile{s} >= profThr; end
    end

    function refreshAll()
        for i = 1:numel(refreshers), refreshers{i}(); end
    end

%% ------------------------------------------------------------------
    function echoTab()
        t = uitab(tg, 'Title', 'Raw echoes');
        g = uigridlayout(t, [4 Ne], 'RowHeight', {22, '1x', '1x', 40});
        infoLabel(g, [1 Ne], sprintf('DMI: %s   |   TR %.2f ms, flip %g deg', res.scan.text, res.cfg.TR*1e3, res.cfg.flip));
        mag = abs(res.imgEcho); ph5 = angle(res.imgEcho);
        mmax = pct(mag(:), 99.9); if mmax <= 0, mmax = 1; end
        ks = zeros(1, 2*Ne);
        for e = 1:Ne
            ks(e)    = addPanel(g, 2, e, reshape(mag(:,:,:,e,:), Nr, Np, Nz, nPh), 'fixed', [0 mmax], gray(256), ...
                                sprintf('|echo %d|  TE %.2f ms', e, res.TE(e)*1e3), []);
            ks(Ne+e) = addPanel(g, 3, e, reshape(ph5(:,:,:,e,:), Nr, Np, Nz, nPh), 'fixed', [-pi pi], hsv(256), ...
                                sprintf('phase echo %d', e), []);
        end
        zE = z0;
        sliceSlider(g, 4, [1 Ne], Nz, 'DMI slice', @setZ, z0);
        refreshers{end+1} = @() updPanels(ks, zE);
        function setZ(z), zE = z; updPanels(ks, z); end
    end

%% ------------------------------------------------------------------
    function roiTab()
        t = uitab(tg, 'Title', 'ROI');
        g = uigridlayout(t, [2 2], 'RowHeight', {'1x', 40}, 'ColumnWidth', {'1x', 460});
        zR = z0;
        ax = uiaxes(g); ax.Layout.Row = 1; ax.Layout.Column = 1;
        refs = [{'echo magnitude (RSS over echoes)'}, arrayfun(@(e) sprintf('echo %d', e), 1:Ne, 'uni', 0), res.names];
        hImg = imagesc(ax, zeros(Nr, Np));
        hold(ax, 'on');
        hRoi = image(ax, cat(3, ones(Nr, Np), 0.2*ones(Nr, Np), 0.2*ones(Nr, Np)), 'AlphaData', zeros(Nr, Np));
        hold(ax, 'off');
        axis(ax, 'image'); axis(ax, 'off'); colormap(ax, gray(256)); colorbar(ax);
        ax.Toolbar.Visible = 'off';
        title(ax, 'draw the ROI here (red = inside)', 'FontWeight', 'normal');
        sliceSlider(g, 2, 1, Nz, 'DMI slice', @setZ, z0);

        c = uigridlayout(g, [13 2], 'ColumnWidth', {'1x', '1x'}, ...
            'RowHeight', {22, 26, 30, 30, 26, 30, 30, 10, 26, 26, 10, '1x', 30});
        c.Layout.Row = [1 2]; c.Layout.Column = 2;
        l = uilabel(c, 'Text', 'Reference image'); l.Layout.Row = 1; l.Layout.Column = [1 2];
        ddRef = uidropdown(c, 'Items', refs, 'ValueChangedFcn', @(~,~) showRef());
        ddRef.Layout.Row = 2; ddRef.Layout.Column = [1 2];
        b1 = uibutton(c, 'Text', 'Draw polygon',  'ButtonPushedFcn', @(~,~) drawROI('polygon'));
        b1.Layout.Row = 3; b1.Layout.Column = 1;
        b2 = uibutton(c, 'Text', 'Draw freehand', 'ButtonPushedFcn', @(~,~) drawROI('freehand'));
        b2.Layout.Row = 3; b2.Layout.Column = 2;
        b3 = uibutton(c, 'Text', 'Draw ellipse',  'ButtonPushedFcn', @(~,~) drawROI('ellipse'));
        b3.Layout.Row = 4; b3.Layout.Column = 1;
        ddMode = uidropdown(c, 'Items', {'new ROI', 'add to ROI', 'subtract from ROI'});
        ddMode.Layout.Row = 4; ddMode.Layout.Column = 2;
        cbAll = uicheckbox(c, 'Text', 'apply to all slices', 'Value', true, 'Enable', onOff(Nz > 1));
        cbAll.Layout.Row = 5; cbAll.Layout.Column = [1 2];
        b4 = uibutton(c, 'Text', 'Clear ROI', 'ButtonPushedFcn', @(~,~) clearROI());
        b4.Layout.Row = 6; b4.Layout.Column = 1;
        b5 = uibutton(c, 'Text', 'Save ROI...', 'ButtonPushedFcn', @(~,~) saveROI());
        b5.Layout.Row = 7; b5.Layout.Column = 1;
        b6 = uibutton(c, 'Text', 'Load ROI...', 'ButtonPushedFcn', @(~,~) loadROI());
        b6.Layout.Row = 7; b6.Layout.Column = 2;
        cbP = uicheckbox(c, 'Text', 'hide voxels with bSSFP profile below', 'Value', false, 'Enable', onOff(hasP), ...
                         'ValueChangedFcn', @(src,~) setProf(src.Value, []));
        cbP.Layout.Row = 9; cbP.Layout.Column = [1 2];
        spP = uispinner(c, 'Value', profThr, 'Limits', [0 1], 'Step', 0.05, 'Enable', onOff(hasP), ...
                        'ValueChangedFcn', @(src,~) setProf([], src.Value));
        spP.Layout.Row = 10; spP.Layout.Column = 1;
        tb = uitable(c, 'ColumnName', {'', 'mean (slice)', 'SD (slice)', 'mean (all)', 'SD (all)', 'N (all)'}, ...
                     'RowName', {}, 'ColumnWidth', {100, 'auto', 'auto', 'auto', 'auto', 'auto'});
        tb.Layout.Row = 12; tb.Layout.Column = [1 2];
        b7 = uibutton(c, 'Text', 'Export ROI stats (csv)...', 'ButtonPushedFcn', @(~,~) exportStats());
        b7.Layout.Row = 13; b7.Layout.Column = [1 2];
        btns = [b1 b2 b3 b4 b5 b6 b7];
        refreshers{end+1} = @() showRef();

        function setZ(z), zR = z; showRef(); end

        function showRef()
            v = ddRef.Value; i = find(strcmp(refs, v), 1);
            if i == 1,           X = sqrt(sum(abs(res.imgEcho(:,:,:,:,ph)).^2, 4));
            elseif i <= 1 + Ne,  X = abs(res.imgEcho(:,:,:,i-1,ph));
            else,                X = res.maps{i-1-Ne}(:,:,:,ph4(res.maps{i-1-Ne}));
            end
            hImg.CData = X(:,:,zR);
            m = pct(X(:), 99.5); if m <= 0, m = 1; end
            caxis(ax, [0 m]);
            hRoi.AlphaData = 0.35 * double(roiOn & roi(:,:,zR));
            updStats();
        end

        function drawROI(kind)
            set(btns, 'Enable', 'off');
            ttl0 = ax.Title.String;
            c0 = onCleanup(@() restoreUI(ttl0)); %#ok<NASGU>
            if strcmp(kind, 'polygon'), hint = 'click the corners, double-click to close; Esc = cancel';
            else, hint = 'click and drag; Esc = cancel'; end
            title(ax, hint, 'FontWeight', 'bold', 'Color', [0.8 0 0]);
            try
                switch kind
                    case 'polygon',  h = drawpolygon(ax, 'Color', 'y');
                    case 'freehand', h = drawfreehand(ax, 'Color', 'y');
                    case 'ellipse',  h = drawellipse(ax, 'Color', 'y');
                end
            catch err
                uialert(fig, err.message, 'Draw ROI'); return
            end
            if isempty(h) || ~isvalid(h) || isempty(h.Position), return; end
            m = createMask(h, hImg);
            delete(h);
            if cbAll.Value, sl = 1:Nz; else, sl = zR; end
            if ~roiOn, roi = false(Nr, Np, Nz); end   % first ROI: nothing selected yet
            m = repmat(m, 1, 1, numel(sl));
            switch ddMode.Value
                case 'new ROI',           roi(:,:,sl) = m;
                case 'add to ROI',        roi(:,:,sl) = roi(:,:,sl) | m;
                case 'subtract from ROI', roi(:,:,sl) = roi(:,:,sl) & ~m;
            end
            roiOn = true;
            refreshAll();
        end

        function restoreUI(t0)
            if isvalid(fig)
                set(btns, 'Enable', 'on');
                title(ax, t0, 'FontWeight', 'normal', 'Color', [0 0 0]);
            end
        end

        function clearROI()
            roi = true(Nr, Np, Nz); roiOn = false; refreshAll();
        end

        function saveROI()
            [f, p] = uiputfile('*.mat', 'Save ROI', 'DMI_roi.mat'); figure(fig);
            if isequal(f, 0), return; end
            mask = roi; active = roiOn; %#ok<NASGU>
            save(fullfile(p, f), 'mask', 'active');
        end

        function loadROI()
            [f, p] = uigetfile('*.mat', 'Load ROI'); figure(fig);
            if isequal(f, 0), return; end
            S = load(fullfile(p, f));
            if ~isfield(S, 'mask') || size(S.mask, 1) ~= Nr || size(S.mask, 2) ~= Np || size(S.mask, 3) ~= Nz
                uialert(fig, sprintf('ROI file must contain ''mask'' of size %d x %d x %d', Nr, Np, Nz), 'Load ROI'); return
            end
            roi = logical(S.mask); roiOn = true; refreshAll();
        end

        function setProf(on, thr)
            if ~isempty(on), profOn = on; end
            if ~isempty(thr), profThr = thr; end
            refreshAll();
        end

        function [rows, D] = statsData(p)
            rows = [res.names, {'B0 2H [Hz]', 'SD 2H [Hz]', 'residual'}];
            vols = [res.maps, {res.fmapD, res.fsigD, res.residual}];
            D = zeros(numel(rows), 5);
            for k = 1:numel(rows)
                if k <= nS, M = smask(k); else, M = roi; end
                X = vols{k}; X = X(:,:,:,min(p, size(X,4)));
                M = M(:,:,:,min(p, size(M,4)));
                Xz = X(:,:,zR); Mz = M(:,:,zR);
                D(k,:) = [mean(Xz(Mz)), std(Xz(Mz)), mean(X(M)), std(X(M)), nnz(M)];
            end
        end

        function updStats()
            [rows, D] = statsData(ph);
            tb.Data = [rows(:), num2cell(round(D(:,1:4)*1000)/1000), num2cell(D(:,5))];
        end

        function exportStats()
            [f, p] = uiputfile('*.csv', 'Export ROI stats', 'DMI_roi_stats.csv'); figure(fig);
            if isequal(f, 0), return; end
            fid = fopen(fullfile(p, f), 'w');
            fprintf(fid, 'file,%s\nROI active,%d\nprofile threshold,%g\nslice,%d\n', res.cfg.dmiFile, roiOn, profOn*profThr, zR);
            for q = 1:nPh
                [rows, D] = statsData(q);
                fprintf(fid, '\ncardiac phase,%d of %d\nquantity,mean_slice,SD_slice,mean_all,SD_all,N_all\n', q, nPh);
                for k = 1:numel(rows), fprintf(fid, '%s,%g,%g,%g,%g,%d\n', rows{k}, D(k,1:4), D(k,5)); end
            end
            fclose(fid);
        end
    end

%% ------------------------------------------------------------------
    function fieldmapTab()
        t = uitab(tg, 'Title', 'Field map');
        if ~res.fm.used
            g = uigridlayout(t, [1 1]);
            uilabel(g, 'Text', 'No field map raw data selected: B0 = 0 Hz was assumed.', ...
                    'HorizontalAlignment', 'center', 'FontSize', 16);
            return
        end
        g = uigridlayout(t, [5 3], 'RowHeight', {40, '1x', 40, '1x', 40});
        txt = sprintf('Field map: %s', res.fm.scan.text);
        if isfield(res.fm, 'carrierOffset')
            txt = sprintf('%s\nDMI: %s   |   carrier offset (1H f0 scaled to 2H - DMI f0) = %.1f Hz (%.2f ppm), included in the 2H map', ...
                txt, res.scan.text, res.fm.carrierOffset, res.fm.carrierOffset/res.f0*1e6);
        else
            txt = sprintf('%s\nDMI: %s', txt, res.scan.text);
        end
        infoLabel(g, [1 3], txt);
        f1 = res.fm.f1H; v1 = res.fm.valid; m1 = res.fm.mag;
        nF = size(f1, 3);
        mm = pct(m1(:), 99.5); if mm <= 0, mm = 1; end
        k1 = [addPanel(g, 2, 1, f1, 'fixed', robustLim(f1(v1), true), jet(256), ...
                       sprintf('1H B0 [Hz] (%s), masked', res.fm.method), @() v1), ...
              addPanel(g, 2, 2, m1, 'fixed', [0 mm], gray(256), '1H magnitude', []), ...
              addPanel(g, 2, 3, double(v1), 'fixed', [0 1], gray(2), 'mask used (white)', [])];
        sliceSlider(g, 3, [1 3], nF, 'field-map slice', @(z) updPanels(k1, z), 1);
        updPanels(k1, 1);
        ttl = '2H voxel mean B0 [Hz]';
        if isfield(res.fm, 'dmiSlices') && numel(res.fm.dmiSlices) < Nz
            if any(res.fmapD(:,:,setdiff(1:Nz, res.fm.dmiSlices)) ~= 0, 'all')
                ttl = sprintf('2H B0 [Hz] (from DMI slice %d, copied)', res.fm.dmiSlices);
            else
                ttl = sprintf('2H B0 [Hz] (only DMI slice %d corrected)', res.fm.dmiSlices);
            end
        end
        zD = z0;
        k2 = [addPanel(g, 4, 1, res.fmapD, 'ctr', [], jet(256), ttl, @() roi), ...
              addPanel(g, 4, 2, res.fsigD, 'pos', [], parula(256), '2H intravoxel SD [Hz]', @() roi)];
        sliceSlider(g, 5, [1 3], Nz, 'DMI slice', @setZ, z0);
        refreshers{end+1} = @() updPanels(k2, zD, true);
        function setZ(z), zD = z; updPanels(k2, z); end
    end

%% ------------------------------------------------------------------
    function speciesTab()
        t = uitab(tg, 'Title', 'Species maps');
        nr = 1 + hasP;
        g = uigridlayout(t, [nr+1 nS+1], 'RowHeight', [repmat({'1x'}, 1, nr), {40}]);
        ks = [];
        for s = 1:nS
            ks(end+1) = addPanel(g, 1, s, res.maps{s}, 'pos', [], parula(256), res.names{s}, @() smask(s)); %#ok<AGROW>
            if hasP
                ks(end+1) = addPanel(g, 2, s, res.profile{s}, 'fixed', [0 1], parula(256), ...
                                     [res.names{s}, ' bSSFP profile'], @() roi); %#ok<AGROW>
            end
        end
        ks(end+1) = addPanel(g, 1, nS+1, res.residual, 'pos', [], parula(256), 'fit residual', @() roi);
        zS = z0;
        sliceSlider(g, nr+1, [1 nS+1], Nz, 'DMI slice', @setZ, z0);
        refreshers{end+1} = @() updPanels(ks, zS, true);
        function setZ(z), zS = z; updPanels(ks, z); end
    end

%% ------------------------------------------------------------------
    function overlayTab()
        ov = res.overlay;
        hasXY = isfield(ov, 'I');          % sampling coordinates (needed to mask)
        t = uitab(tg, 'Title', 'Overlay on 1H');
        g = uigridlayout(t, [3 nS], 'RowHeight', {'1x', 40, 40});
        nSl = numel(ov.labels);
        cur = 1; if isfield(ov, 'z0'), cur = ov.z0; end
        vS = ones(1, nS);
        ax = gobjects(1, nS); hB = gobjects(1, nS); hT = gobjects(1, nS);
        for s = 1:nS
            ax(s) = uiaxes(g); ax(s).Layout.Row = 1; ax(s).Layout.Column = s;
            hB(s) = image(ax(s), zeros(size(ov.anat,1), size(ov.anat,2), 3));
            hold(ax(s), 'on');
            hT(s) = imagesc(ax(s), ov.maps{s}(:,:,1,1));
            hold(ax(s), 'off');
            axis(ax(s), 'image'); axis(ax(s), 'off');
            colormap(ax(s), jet(256)); colorbar(ax(s));
            title(ax(s), ov.names{s}, 'Interpreter', 'none');
            ax(s).Toolbar.Visible = 'off';
        end
        sl = sliceSlider(g, 2, [1 nS], nSl, '', @setSlice, cur);
        c = uigridlayout(g, [1 10], 'Padding', [0 0 0 0], ...
            'ColumnWidth', {'fit', 70, 'fit', 70, 'fit', 70, 'fit', 110, 'fit', 110});
        c.Layout.Row = 3; c.Layout.Column = [1 nS];
        uilabel(c, 'Text', 'color max (x 99.5th pct)');
        spMax = uispinner(c, 'Value', res.cfg.ovScale, 'Limits', [0.01 10], 'Step', 0.05, 'ValueChangedFcn', @(~,~) draw());
        uilabel(c, 'Text', 'threshold (fraction)');
        spThr = uispinner(c, 'Value', res.cfg.ovThresh, 'Limits', [0 1], 'Step', 0.05, 'ValueChangedFcn', @(~,~) draw());
        uilabel(c, 'Text', 'opacity');
        spA = uispinner(c, 'Value', 1, 'Limits', [0 1], 'Step', 0.1, 'ValueChangedFcn', @(~,~) draw());
        uilabel(c, 'Text', 'scale');
        ddS = uidropdown(c, 'Items', {'common', 'per species'}, 'Value', 'common', 'ValueChangedFcn', @(~,~) draw());
        uilabel(c, 'Text', 'colormap');
        cm = {'jet', 'hot', 'parula'}; if exist('turbo', 'file'), cm{end+1} = 'turbo'; end
        ddC = uidropdown(c, 'Items', cm, 'Value', 'jet', 'ValueChangedFcn', @(~,~) draw());
        lbl = sl.UserData;
        refreshers{end+1} = @() rescale();

        function setSlice(i), cur = i; draw(); end

        function rescale()
            % robust colour max per species on the DMI grid, inside the mask (all phases)
            for ss = 1:nS
                x = maskSel(res.maps{ss}, smask(ss));
                vS(ss) = max(pct(x, 99.5), eps);
            end
            draw();
        end

        function B = ovSlice(s, i)
            q = min(ph, size(ov.maps{s}, 4));
            if ~hasXY || (~roiOn && ~profOn), B = ov.maps{s}(:,:,i,q); return; end
            M = smask(s); M = M(:,:,:,min(ph, size(M,4)));
            X = res.maps{s}(:,:,:,q) .* M;
            if strcmp(ov.mode, 'DMI')
                B = interp2(X(:,:,i), double(ov.J), double(ov.I), 'linear', 0);
            elseif Nz > 1
                B = interp3(X, double(ov.J(:,:,i)), double(ov.I(:,:,i)), double(ov.K(:,:,i)), 'linear', 0);
            else
                B = interp2(X, double(ov.J(:,:,i)), double(ov.I(:,:,i)), 'linear', 0);
            end
        end

        function draw()
            a = ov.anat(:,:,min(cur, size(ov.anat,3)));
            a = a - min(a(:)); a = a / max(max(a(:)), eps);
            rgb = repmat(a.^0.7, [1 1 3]);
            for ss = 1:nS
                if strcmp(ddS.Value, 'common'), vm = max(vS); else, vm = vS(ss); end
                vm = max(spMax.Value * vm, eps);
                B = ovSlice(ss, cur);
                Bn = min(B / vm, 1);
                hB(ss).CData = rgb;
                hT(ss).CData = B;
                hT(ss).AlphaData = spA.Value * Bn .* (Bn > spThr.Value);
                caxis(ax(ss), [0 vm]);
                colormap(ax(ss), feval(ddC.Value, 256));
            end
            txt = ov.labels{cur};
            if nPh > 1, txt = sprintf('%s   |  cardiac phase %d/%d', txt, ph, nPh); end
            if isgraphics(lbl), lbl.Text = txt; end
        end
    end

%% ------------------------------------------------------------------
    function modelTab()
        % (1) bSSFP profile on one absolute frequency axis (0 = RF centre
        %     frequency) with every species at its own position
        % (2) NSA vs echo spacing, including the bSSFP profile weighting
        t = uitab(tg, 'Title', 'Signal model / NSA');
        g = uigridlayout(t, [2 3], 'RowHeight', {'1x', 92});
        axP = mkAx(g, 1, 1); axN = mkAx(g, 1, 2); axF = mkAx(g, 1, 3);
        c = uigridlayout(g, [2 16], 'Padding', [0 0 0 0], 'RowHeight', {24, '1x'}, ...
            'ColumnWidth', {'fit', 65, 'fit', 65, 'fit', 'fit', 65, 'fit', 65, 'fit', 60, 'fit', 'fit', 'fit', '1x', 1});
        c.Layout.Row = 2; c.Layout.Column = [1 3];
        sg0 = 0; sv = sigMask();
        if res.fm.used && any(sv(:)), sg0 = round(median(res.fsigD(sv))*10)/10; end
        uilabel(c, 'Text', 'centre frequency [ppm]');
        spC = uispinner(c, 'Value', res.cfg.ppmCarrier, 'Limits', [-20 20], 'Step', 0.1, 'ValueChangedFcn', @(~,~) drawModel());
        uilabel(c, 'Text', 'offset (line) [Hz]');
        spB = uispinner(c, 'Value', 0, 'Limits', [-500 500], 'Step', 1, 'ValueChangedFcn', @(~,~) drawModel());
        uibutton(c, 'Text', 'measured B0', 'Enable', onOff(res.fm.used), 'ButtonPushedFcn', @(~,~) useMeasured(), ...
            'Tooltip', 'median 2H B0 in the ROI (or in the signal voxels)');
        uilabel(c, 'Text', 'TR [ms]');
        spTR = uispinner(c, 'Value', res.cfg.TR*1e3, 'Limits', [1 2000], 'Step', 0.5, 'ValueChangedFcn', @(~,~) drawModel());
        uilabel(c, 'Text', 'flip [deg]');
        spFA = uispinner(c, 'Value', res.cfg.flip, 'Limits', [1 180], 'Step', 5, 'ValueChangedFcn', @(~,~) drawModel());
        uilabel(c, 'Text', 'intravoxel SD [Hz]');
        spSg = uispinner(c, 'Value', sg0, 'Limits', [0 100], 'Step', 1, 'ValueChangedFcn', @(~,~) drawModel());
        cbMC = uicheckbox(c, 'Text', 'Monte Carlo check', 'Value', true, 'ValueChangedFcn', @(~,~) drawModel());
        uibutton(c, 'Text', 'Back to scan values', 'ButtonPushedFcn', @(~,~) resetModel());
        uilabel(c, 'Text', sprintf('  fit model used: %s', res.cfg.fitMethod), 'FontWeight', 'bold');
        ex = uitextarea(c, 'Editable', 'off', 'FontSize', 11, 'Value', ['Left: bSSFP signal per unit M0 of every species (own T1/T2, not ', ...
            'normalised), each profile shifted by its chemical shift from the centre frequency. The vertical line = one frequency offset ', ...
            '(B0 / carrier detuning) seen by all species: where it crosses the curves you read the relative signal of the species. ', ...
            'Right: NSA = effective number of averages per species after the least-squares species fit, vs echo spacing dTE (Ne, TE1 ', ...
            'kept, TR grows with the readout). Solid: bssfp, species at the line on the left, one common reference for all species (strongest ', ...
            'species at its profile peak, fully separated = Ne). Dashed: spoiled GRE with the same TR and echoes, every species at its own Ernst angle, absolute signal on the same reference, so solid vs dashed = bSSFP vs GRE SNR efficiency (GRE uses T2 decay; real T2* is shorter). Dotted: classic NSA (unit amplitude, no T1/T2/flip) = how well the echoes separate the species. Markers: noisy simulated fits. Third plot: the same NSA vs flip angle at the scan dTE / TR (o = best bSSFP flip, squares = GRE at Ernst angle). Nothing here changes the reconstruction.']);
        ex.Layout.Row = 2; ex.Layout.Column = [1 16];
        colS = lines(nS);

        function resetModel()
            spC.Value = res.cfg.ppmCarrier; spB.Value = 0; spTR.Value = res.cfg.TR*1e3;
            spFA.Value = res.cfg.flip; spSg.Value = sg0; drawModel();
        end

        function moveLine(e)
            try, x = e.IntersectionPoint(1); catch, return; end
            spB.Value = min(max(round(x*10)/10, spB.Limits(1)), spB.Limits(2)); drawModel();
        end

        function useMeasured()
            if roiOn, m = roi; else, m = sigMask(); end
            b = res.fmapD(m);
            if isempty(b), return; end
            spB.Value = round(median(b)*10)/10; drawModel();
        end

        function drawModel()
            sp = res.cfg.species;
            P = struct('TE', res.TE, 'TR', spTR.Value*1e-3, 'flip', spFA.Value, 'sigma', spSg.Value, 'b0', spB.Value, ...
                       'names', {sp(:,1).'}, 'ppm', [sp{:,2}], 'T1', [sp{:,3}], 'T2', [sp{:,4}], ...
                       'ppmCarrier', spC.Value, 'f0', res.f0, 'nMC', 300*cbMC.Value);
            try
                M = DMI_signalModel(P);
            catch err
                uialert(fig, err.message, 'Signal model'); return
            end
            TRm = P.TR; Ne_ = numel(res.TE);

            % ---- (1) profiles, each shifted by its chemical shift, absolute |Mxy|/M0 ----
            cla(axP); hold(axP, 'on');
            ym = max(max(cellfun(@max, M.prof))*1.35, eps);
            hl = gobjects(1, nS);
            for j = 1:nS
                hl(j) = plot(axP, M.x, M.prof{j}, '-', 'Color', colS(j,:), 'LineWidth', 1.6, 'HitTest', 'off');
            end
            x0 = spB.Value;
            plot(axP, [x0 x0], [0 ym], 'k-', 'LineWidth', 1.5, 'HitTest', 'off');
            [~, o] = sort(M.at, 'descend');
            for k = 1:nS
                j = o(k);
                plot(axP, x0, M.at(j), 'o', 'MarkerSize', 9, 'MarkerFaceColor', colS(j,:), 'MarkerEdgeColor', 'k', 'HitTest', 'off');
                text(axP, x0, ym*(0.95 - 0.07*(k-1)), sprintf('  %s: %.3f  (%.2f x %s)', sp{j,1}, M.at(j), M.at(j)/max(M.at(1), eps), sp{1,1}), ...
                     'Color', colS(j,:)*0.85, 'FontWeight', 'bold', 'FontSize', 10, 'Interpreter', 'none', 'HitTest', 'off');
            end
            hold(axP, 'off'); xlim(axP, M.x([1 end]).'); ylim(axP, [0 ym]); grid(axP, 'on');
            legend(axP, hl, arrayfun(@(j) sprintf('%s %.2f ppm (shift %+.1f Hz, T1/T2 %g/%g ms)', sp{j,1}, sp{j,2}, -M.dfs(j), ...
                   sp{j,3}*1e3, sp{j,4}*1e3), 1:nS, 'uni', 0), 'Location', 'southwest', 'Interpreter', 'none', 'FontSize', 8);
            nt = ''; if ~strcmp(res.cfg.fitMethod, 'bssfp'), nt = sprintf(' [%s fit: profile not used]', res.cfg.fitMethod); end
            title(axP, {sprintf('bSSFP signal / M0, echo %d (TE %.1f ms), TR %.1f ms, flip %g', M.iTE, res.TE(M.iTE)*1e3, TRm*1e3, spFA.Value), ...
                  sprintf('line: offset %+.1f Hz; centre %.6f MHz = %.2f ppm%s', x0, res.f0/1e6, spC.Value, nt)}, ...
                  'FontWeight', 'normal', 'FontSize', 10);
            xlabel(axP, sprintf('frequency offset seen by all species [Hz]  (1 ppm = %.1f Hz, 1/TR = %.1f Hz)', M.hzPerPpm, 1/TRm));
            ylabel(axP, '|Mxy| / M0');

            % ---- (2) NSA vs echo spacing ----
            cla(axN); hold(axN, 'on');
            h1 = gobjects(1, nS);
            for j = 1:nS
                h1(j) = plot(axN, M.dTE*1e3, M.nsa.bssfp(:,j), '-', 'Color', colS(j,:), 'LineWidth', 1.8);
                plot(axN, M.dTE*1e3, M.nsa.gre(:,j), '--', 'Color', colS(j,:), 'LineWidth', 1.2);
                plot(axN, M.dTE*1e3, M.nsa.classic(:,j), ':', 'Color', colS(j,:), 'LineWidth', 1.4);
                if ~isempty(M.dTEmc)
                    plot(axN, M.dTEmc*1e3, M.nsaMC.bssfp(:,j), 'o', 'Color', colS(j,:), 'MarkerFaceColor', colS(j,:), 'MarkerSize', 5);
                    plot(axN, M.dTEmc*1e3, M.nsaMC.gre(:,j), 's', 'Color', colS(j,:), 'MarkerSize', 5);
                end
            end
            yl = [0 Ne_*1.15];
            plot(axN, M.dTE([1 end])*1e3, [Ne_ Ne_], '-', 'Color', [0.6 0.6 0.6]);
            text(axN, M.dTE(end)*1e3, Ne_, 'max = Ne ', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
            plot(axN, M.dTEscan*1e3*[1 1], yl, 'k-', 'LineWidth', 1.5);
            text(axN, M.dTEscan*1e3, yl(2)*0.98, sprintf(' this scan: dTE %.2f ms', M.dTEscan*1e3), 'VerticalAlignment', 'top', 'FontSize', 9);
            hold(axN, 'off'); grid(axN, 'on'); xlim(axN, M.dTE([1 end]).'*1e3); ylim(axN, yl);
            legend(axN, h1, res.names, 'Location', 'northeast', 'Interpreter', 'none');
            title(axN, {sprintf('NSA vs echo spacing (Ne %d, TE1 %.2f ms, TR %.1f ms +%d ms per ms)', Ne_, res.TE(1)*1e3, TRm*1e3, Ne_-1), ...
                   sprintf('solid: bSSFP %g deg, dashed: GRE at Ernst, dotted: classic', spFA.Value)}, ...
                   'FontWeight', 'normal', 'FontSize', 10);
            xlabel(axN, 'echo spacing dTE [ms]'); ylabel(axN, 'NSA');

            % ---- (3) NSA vs flip angle at the scan dTE / TR ----
            cla(axF); hold(axF, 'on');
            h3 = gobjects(1, nS);
            for j = 1:nS
                h3(j) = plot(axF, M.flip, M.nsaFlip.bssfp(:,j), '-', 'Color', colS(j,:), 'LineWidth', 1.8);
                plot(axF, M.flip, M.nsaFlip.gre(:,j), '--', 'Color', colS(j,:), 'LineWidth', 1.2);
                plot(axF, M.flip([1 end]), M.nsaFlip.classic(j)*[1 1], ':', 'Color', colS(j,:), 'LineWidth', 1.4);
                % spoiled GRE optimum = Ernst angle
                plot(axF, M.ernst(j), M.nsaFlip.greErnst(j), 's', 'MarkerSize', 8, 'MarkerFaceColor', colS(j,:), 'MarkerEdgeColor', 'k');
                [mb, ib] = max(M.nsaFlip.bssfp(:,j));
                plot(axF, M.flip(ib), mb, 'o', 'MarkerSize', 8, 'MarkerFaceColor', colS(j,:), 'MarkerEdgeColor', 'k');
            end
            ylF = [0 Ne_*1.15];
            plot(axF, M.flip([1 end]), [Ne_ Ne_], '-', 'Color', [0.6 0.6 0.6]);
            plot(axF, spFA.Value*[1 1], ylF, 'k-', 'LineWidth', 1.5);
            text(axF, spFA.Value, ylF(2)*0.98, sprintf(' flip %g deg', spFA.Value), 'VerticalAlignment', 'top', 'FontSize', 9);
            hold(axF, 'off'); grid(axF, 'on'); xlim(axF, M.flip([1 end]).'); ylim(axF, ylF);
            legend(axF, h3, arrayfun(@(j) sprintf('%s (Ernst %.0f, bSSFP best %.0f deg)', res.names{j}, M.ernst(j), ...
                   M.flip(find(M.nsaFlip.bssfp(:,j) == max(M.nsaFlip.bssfp(:,j)), 1))), 1:nS, 'uni', 0), ...
                   'Location', 'northeast', 'Interpreter', 'none', 'FontSize', 8);
            title(axF, {sprintf('NSA vs flip angle (scan dTE %.2f ms, TR %.1f ms)', M.dTEscan*1e3, TRm*1e3), ...
                   'solid: bSSFP, dashed: GRE at that flip, dotted: classic; o / squares = optima'}, ...
                   'FontWeight', 'normal', 'FontSize', 10);
            xlabel(axF, 'flip angle [deg]'); ylabel(axF, 'NSA');
        end
        drawModel();
    end

    function m = sigMask()
        if isfield(res, 'sigvox') && nnz(res.sigvox) >= 20, m = res.sigvox;
        else   % low SNR (natural abundance) or older results: brightest voxels (echo RMS > half of the 99th pct)
            a = sqrt(sum(abs(sum(res.imgEcho, 5)).^2, 4)); m = a > 0.5*pct(a(:), 99);
        end
    end

    function s = roiTag()
        if roiOn, s = ' in the ROI'; else, s = ''; end
    end

%% ------------------------------------------------------------------
    function q = ph4(X)
        q = min(ph, size(X, 4));
    end

    function k = addPanel(g, r, c, data, limMode, lim, cmap, ttl, maskFun)
        % image panel on a volume [Nr Np Nz (nPh)];
        % limMode 'fixed' | 'pos' | 'sym' | 'ctr' (auto, inside the mask, all phases)
        ax = uiaxes(g); ax.Layout.Row = r; ax.Layout.Column = c;
        h = imagesc(ax, data(:,:,1,1));
        colormap(ax, cmap); colorbar(ax);
        axis(ax, 'image'); axis(ax, 'off');
        title(ax, ttl, 'Interpreter', 'none', 'FontWeight', 'normal');
        ax.Toolbar.Visible = 'off';
        P = struct('ax', ax, 'h', h, 'data', data, 'mode', limMode, 'lim', lim, 'mask', {maskFun}, 'M', []);
        panels{end+1} = P;
        k = numel(panels);
        relim(k);
    end

    function relim(k)
        P = panels{k};
        if ~isempty(P.mask), P.M = P.mask(); else, P.M = []; end
        if ~strcmp(P.mode, 'fixed')
            x = P.data; if ~isempty(P.M), x = maskSel(x, P.M); end
            switch P.mode
                case 'pos', P.lim = [0 pct(x(:), 99.9)];
                case 'sym', P.lim = robustLim(x(:), true);
                case 'ctr', md = median(x(isfinite(x))); P.lim = md + robustLim(x(:) - md, true);
            end
        end
        if isempty(P.lim) || diff(P.lim) <= 0 || any(~isfinite(P.lim)), P.lim = [0 1]; end
        caxis(P.ax, P.lim);
        panels{k} = P;
    end

    function updPanels(ks, z, doRelim)
        if nargin > 2 && doRelim, for k = ks, relim(k); end, end
        for k = ks
            P = panels{k};
            zz = min(z, size(P.data, 3));
            P.h.CData = P.data(:,:,zz,min(ph, size(P.data,4)));
            if ~isempty(P.M), P.h.AlphaData = double(P.M(:,:,zz,min(ph, size(P.M,4)))); end
        end
    end

    function sl = sliceSlider(g, r, cols, n, name, fcn, zStart)
        % [<] [slider] [>] label ; sl.UserData = label handle
        if nargin < 7 || isempty(zStart), zStart = 1; end
        zStart = min(max(round(zStart), 1), n);
        pg = uigridlayout(g, [1 4], 'Padding', [10 0 10 0], 'ColumnWidth', {30, '1x', 30, 440}, 'ColumnSpacing', 8);
        pg.Layout.Row = r; pg.Layout.Column = cols;
        bPrev = uibutton(pg, 'Text', '<', 'Enable', onOff(n > 1));
        if n > 1
            sl = uislider(pg, 'Limits', [1 n], 'Value', zStart, ...
                          'MajorTicks', 1:max(1, ceil(n/20)):n, 'MinorTicks', []);
        else
            sl = uislider(pg, 'Limits', [0 1], 'Value', 0, 'Enable', 'off', 'MajorTicks', [], 'MinorTicks', []);
        end
        bNext = uibutton(pg, 'Text', '>', 'Enable', onOff(n > 1));
        lb = uilabel(pg, 'Text', sprintf('%s %d/%d', name, zStart, n));
        sl.UserData = lb;
        cur = zStart;
        if n > 1
            % update on release only: redrawing on every ValueChanging event
            % queues up hundreds of uiaxes redraws in R2019b and freezes the
            % window (it cannot even be closed until the queue is done)
            sl.ValueChangedFcn  = @(src, ~) go(src.Value);
            bPrev.ButtonPushedFcn = @(~,~) step(-1);
            bNext.ButtonPushedFcn = @(~,~) step(+1);
            set([sl bPrev bNext], 'BusyAction', 'cancel', 'Interruptible', 'off');
        end
        if zStart ~= 1, try, fcn(zStart); catch, end, end
        function step(d)
            z = min(max(cur + d, 1), n);
            sl.Value = z; go(z);
        end
        function go(v)
            z = min(max(round(v), 1), n);
            if z == cur, return; end
            cur = z;
            if ~isempty(name), lb.Text = sprintf('%s %d/%d', name, z, n); end
            try
                fcn(z);
            catch err
                fprintf(2, 'DMI_viewer slider error: %s\n', getReport(err));
                uialert(fig, sprintf('%s\n(%s, line %d)', err.message, err.stack(1).name, err.stack(1).line), 'Display error');
            end
        end
    end
end

function ax = mkAx(g, r, c)
ax = uiaxes(g); ax.Layout.Row = r; ax.Layout.Column = c;
ax.Toolbar.Visible = 'off';
end

function lb = infoLabel(g, cols, txt)
lb = uilabel(g, 'Text', txt, 'FontWeight', 'bold', 'FontColor', [0.1 0.25 0.5]);
lb.Layout.Row = 1; lb.Layout.Column = cols;
end

function x = maskSel(x, M)
% x(M) with a 3D mask broadcast over phases
if size(M, 4) < size(x, 4), M = repmat(M, 1, 1, 1, size(x, 4)); end
if size(x, 4) < size(M, 4), x = repmat(x, 1, 1, 1, size(M, 4)); end
x = x(M);
end

function lim = robustLim(x, symmetric)
x = x(isfinite(x));
if isempty(x), lim = [-1 1]; return; end
if symmetric
    m = pct(abs(x), 99); if m <= 0, m = 1; end
    lim = [-m m];
else
    lim = [min(x) pct(x, 99)];
    if lim(2) <= lim(1), lim(2) = lim(1) + 1; end
end
end

function v = pct(x, p)
% percentile without the Statistics Toolbox
x = sort(x(isfinite(x(:))));
if isempty(x), v = 0; return; end
v = x(max(1, min(numel(x), round(p/100*numel(x)))));
end

function s = onOff(tf)
if tf, s = 'on'; else, s = 'off'; end
end
