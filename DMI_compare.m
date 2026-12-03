function fig = DMI_compare(items)
% fig = DMI_compare(items)
% Compare the 1H overlays of several DMI scans (e.g. repeated scans after
% glucose intake), sorted by scan time.
%   items : cell array of DMI_runRecon results (res structs) and/or result
%           .mat file names; empty -> file dialog. More scans can be added
%           from the window.
% - one panel per scan with its scan time and time after the first scan
% - common colour scale (so changes over time are visible) or per scan
% - slice slider = DMI slice offset from the slice nearest to the 1H plane
% - Draw ROI on the first panel: the ROI is carried to the other scans in
%   patient coordinates (via each scan's 1H geometry) and the ROI mean of
%   every species is plotted against time (minutes after the first scan)
%
% Jie Xiang, Yale MRRC

if nargin < 1, items = {}; end
if ~iscell(items), items = {items}; end
E = struct('label', {}, 'protocol', {}, 'file', {}, 'start', {}, 'stop', {}, 'scanText', {}, ...
           'ov', {}, 'names', {}, 'nPh', {}, 'z0', {}, 'nSl', {}, 'f0', {}, 'geo', {});
fig = uifigure('Name', 'DMI - compare scans', 'Position', [60 40 1500 920]);
fig.CloseRequestFcn = @(~,~) closeMe();
gMain = uigridlayout(fig, [1 2], 'ColumnWidth', {280, '1x'});

% ---- left: scan list ----
gL = uigridlayout(gMain, [5 1], 'RowHeight', {22, '1x', 30, 30, 120}, 'Padding', [0 0 0 0]);
uilabel(gL, 'Text', 'Scans (sorted by scan time)', 'FontWeight', 'bold');
lst = uilistbox(gL, 'Items', {}, 'Multiselect', 'on');
uibutton(gL, 'Text', 'Add result .mat file(s)...', 'ButtonPushedFcn', @(~,~) addFiles());
uibutton(gL, 'Text', 'Remove selected', 'ButtonPushedFcn', @(~,~) removeSel());
info = uitextarea(gL, 'Editable', 'off', 'FontSize', 10, 'Value', {''});

% ---- right: panels / slider / controls / time course ----
gR = uigridlayout(gMain, [4 1], 'RowHeight', {'3x', 34, 34, '1.2x'}, 'Padding', [0 0 0 0]);
pP = uipanel(gR, 'BorderType', 'none');
gS = uigridlayout(gR, [1 4], 'Padding', [10 0 10 0], 'ColumnWidth', {30, '1x', 30, 520});
bPrev = uibutton(gS, 'Text', '<'); sl = uislider(gS, 'Limits', [0 1], 'MajorTicks', [], 'MinorTicks', []);
bNext = uibutton(gS, 'Text', '>'); lbS = uilabel(gS, 'Text', '');
bPrev.ButtonPushedFcn = @(~,~) stepOff(-1); bNext.ButtonPushedFcn = @(~,~) stepOff(1);
sl.ValueChangedFcn = @(s,~) setOff(round(s.Value));
set([sl bPrev bNext], 'BusyAction', 'cancel', 'Interruptible', 'off');
gC = uigridlayout(gR, [1 17], 'Padding', [0 0 0 0], 'ColumnWidth', ...
    {'fit', 110, 'fit', 80, 'fit', 60, 'fit', 60, 'fit', 60, 'fit', 120, 'fit', 70, 90, 70, 90});
uilabel(gC, 'Text', 'species');
ddSp = uidropdown(gC, 'Items', {'-'}, 'ValueChangedFcn', @(~,~) draw());
uilabel(gC, 'Text', 'cardiac phase');
ddPh = uidropdown(gC, 'Items', {'mean'}, 'ValueChangedFcn', @(~,~) draw());
uilabel(gC, 'Text', 'color max');
spMax = uispinner(gC, 'Value', 0.8, 'Limits', [0.01 10], 'Step', 0.05, 'ValueChangedFcn', @(~,~) draw());
uilabel(gC, 'Text', 'threshold');
spThr = uispinner(gC, 'Value', 0.3, 'Limits', [0 1], 'Step', 0.05, 'ValueChangedFcn', @(~,~) draw());
uilabel(gC, 'Text', 'opacity');
spA = uispinner(gC, 'Value', 1, 'Limits', [0 1], 'Step', 0.1, 'ValueChangedFcn', @(~,~) draw());
uilabel(gC, 'Text', 'scale');
ddScale = uidropdown(gC, 'Items', {'common (all scans)', 'per scan'}, 'ValueChangedFcn', @(~,~) draw());
uilabel(gC, 'Text', 'colormap');
cms = {'jet', 'hot', 'parula'}; if exist('turbo', 'file'), cms{end+1} = 'turbo'; end
ddCm = uidropdown(gC, 'Items', cms, 'ValueChangedFcn', @(~,~) draw());
uibutton(gC, 'Text', 'Draw ROI', 'ButtonPushedFcn', @(~,~) drawROI());
uibutton(gC, 'Text', 'Clear', 'ButtonPushedFcn', @(~,~) clearROI());
uibutton(gC, 'Text', 'Export CSV...', 'ButtonPushedFcn', @(~,~) exportCSV());
axT = uiaxes(gR); axT.Toolbar.Visible = 'off';

ax = gobjects(0); hB = gobjects(0); hO = gobjects(0); hR = gobjects(0);
off = 0; offLim = [0 0];
roiP = [];          % ROI polygon in patient coordinates [3 x K] (on the plane of scan 1)
roiNote = '';
busy = false;

for i = 1:numel(items), addItem(items{i}); end
if isempty(items), addFiles(); end
rebuild();
fig.UserData = struct('setROI', @setROIpix, 'stats', @roiStats, 'setOffset', @setOff);   % for scripts

%% ------------------------------------------------------------------
    function closeMe()
        try, delete(findall(fig, '-isa', 'images.roi.ROI')); catch, end
        delete(fig);
    end

    function addFiles()
        [f, p] = uigetfile('*.mat', 'DMI result file(s)', 'MultiSelect', 'on');
        if isvalid(fig), figure(fig); end
        if isequal(f, 0), return; end
        if ischar(f), f = {f}; end
        d = uiprogressdlg(fig, 'Title', 'Loading', 'Message', '', 'Indeterminate', 'on');
        for k = 1:numel(f)
            d.Message = f{k};
            addItem(fullfile(p, f{k}));
        end
        close(d);
        rebuild();
    end

    function addItem(x)
        try
            file = '';
            if ischar(x) || isstring(x)
                file = char(x);
                Sx = load(file, 'res');
                if ~isfield(Sx, 'res'), error('no ''res'' variable in the file'); end
                x = Sx.res;
            end
            if ~isfield(x, 'overlay') || ~x.overlay.used
                error('no 1H overlay in this result (select a 1H DICOM when reconstructing)');
            end
            e = struct();
            if isfield(x, 'scan') && ~isempty(x.scan), sc = x.scan;
            else
                sc = struct('protocol', '', 'start', NaN, 'stop', NaN, 'text', '');
                try, sc = DMI_scanInfo(x.cfg.dmiFile); catch, end
            end
            [~, nm] = fileparts(x.cfg.dmiFile);
            mid = regexp(nm, 'MID0*(\d+)', 'tokens', 'once'); if isempty(mid), mid = {'?'}; end
            prot = sc.protocol; if isempty(prot), prot = nm; end
            e.label = sprintf('MID%s %s', mid{1}, prot);
            e.protocol = prot; e.file = file; if isempty(file), e.file = x.cfg.dmiFile; end
            e.start = sc.start; e.stop = sc.stop; e.scanText = sc.text;
            e.ov = rmfield(x.overlay, intersect(fieldnames(x.overlay), {'I', 'J', 'K'}));
            e.names = x.names; e.nPh = size(x.overlay.maps{1}, 4);
            e.nSl = size(x.overlay.maps{1}, 3);
            e.z0 = 1; if isfield(x.overlay, 'z0'), e.z0 = x.overlay.z0; end
            e.f0 = x.f0;
            e.geo = []; if isfield(x.overlay, 'anatGeo'), e.geo = x.overlay.anatGeo; end
            for q = 1:numel(E)   % same scan twice -> replace
                if strcmp(E(q).file, e.file) && isequal(E(q).start, e.start), E(q) = e; return; end
            end
            E(end+1) = orderfields(e, fieldnames(E));
        catch err
            uialert(fig, sprintf('%s:\n%s', file, err.message), 'Add scan');
        end
    end

    function removeSel()
        if isempty(lst.Value), return; end
        keep = ~ismember(1:numel(E), lst.Value);
        E = E(keep); rebuild();
    end

%% ------------------------------------------------------------------
    function rebuild()
        if ~isempty(E)
            t = [E.start]; t(isnan(t)) = inf;
            [~, o] = sort(t); E = E(o);
        end
        lst.Items = arrayfun(@(e) sprintf('%s  %s', tstr(e.start, 'mm-dd HH:MM'), e.label), E, 'uni', 0);
        lst.ItemsData = 1:numel(E);
        delete(pP.Children);
        n = numel(E);
        ax = gobjects(1, n); hB = ax; hO = ax; hR = ax;
        if n == 0
            g = uigridlayout(pP, [1 1]);
            uilabel(g, 'Text', 'Add DMI result files (.mat) made with DMI_GUI / DMI_runRecon (with a 1H overlay).', ...
                    'HorizontalAlignment', 'center', 'FontSize', 15);
            cla(axT); info.Value = {''}; return
        end
        nc = min(n, 5); nr = ceil(n/nc);
        g = uigridlayout(pP, [nr nc], 'Padding', [0 0 0 0], 'RowSpacing', 4, 'ColumnSpacing', 4);
        for e = 1:n
            ax(e) = uiaxes(g); ax(e).Layout.Row = ceil(e/nc); ax(e).Layout.Column = mod(e-1, nc) + 1;
            ax(e).Toolbar.Visible = 'off';
            H = size(E(e).ov.anat, 1); W = size(E(e).ov.anat, 2);
            hB(e) = image(ax(e), zeros(H, W, 3)); hold(ax(e), 'on');
            hO(e) = imagesc(ax(e), zeros(H, W));
            hR(e) = plot(ax(e), NaN, NaN, 'w-', 'LineWidth', 1.5);
            hold(ax(e), 'off'); axis(ax(e), 'image', 'off'); colorbar(ax(e));
        end
        % species / phases
        nmAll = E(1).names;
        for e = 2:n, nmAll = [nmAll, setdiff(E(e).names, nmAll, 'stable')]; end %#ok<AGROW>
        v = ddSp.Value; ddSp.Items = nmAll; if ismember(v, nmAll), ddSp.Value = v; end
        mp = max([E.nPh]);
        v = ddPh.Value; ddPh.Items = [{'mean'}, arrayfun(@num2str, 1:mp, 'uni', 0)];
        if ismember(v, ddPh.Items), ddPh.Value = v; end
        % slice offsets relative to the slice nearest the 1H plane
        offLim = [min(1 - [E.z0]), max([E.nSl] - [E.z0])];
        off = min(max(off, offLim(1)), offLim(2));
        if diff(offLim) > 0
            sl.Limits = offLim; sl.MajorTicks = offLim(1):offLim(2); sl.Enable = 'on';
        else
            sl.Limits = [-0.5 0.5]; sl.MajorTicks = []; sl.Enable = 'off';
        end
        sl.Value = off; bPrev.Enable = sl.Enable; bNext.Enable = sl.Enable;
        % info
        t0 = firstTime();
        txt = {};
        for e = 1:n
            txt{end+1} = sprintf('#%d %s', e, E(e).label); %#ok<AGROW>
            txt{end+1} = sprintf('   %s', E(e).scanText); %#ok<AGROW>
            if ~isnan(t0) && ~isnan(E(e).start), txt{end+1} = sprintf('   mid-scan +%.1f min', (tmid(e) - t0)*1440); end %#ok<AGROW>
        end
        info.Value = txt;
        draw();
    end

    function stepOff(d), setOff(off + d); end
    function setOff(o)
        o = min(max(o, offLim(1)), offLim(2));
        sl.Value = o;
        if o == off && ~isempty(lbS.Text), return; end
        off = o; draw();
    end

%% ------------------------------------------------------------------
    function t = tmid(e)
        t = (E(e).start + E(e).stop)/2;
    end
    function t0 = firstTime()
        t0 = NaN;
        if ~isempty(E), t0 = min(arrayfun(@tmid, 1:numel(E))); end
    end

    function [B, A, z, ok] = shown(e, spName)
        % overlay map + 1H background of scan e at the current offset / phase / species
        ov = E(e).ov; z = E(e).z0 + off; ok = z >= 1 && z <= E(e).nSl;
        A = ov.anat(:,:,min(max(z, 1), size(ov.anat, 3)));
        A = A - min(A(:)); A = A / max(max(A(:)), eps);
        if nargin < 2, spName = ddSp.Value; end
        s = find(strcmp(E(e).names, spName), 1);
        if ~ok || isempty(s), B = zeros(size(A)); ok = false; return; end
        X = ov.maps{s}(:,:,z,:);
        if strcmp(ddPh.Value, 'mean'), B = mean(X, 4);
        else, B = X(:,:,1,min(str2double(ddPh.Value), size(X, 4))); end
    end

    function draw()
        if busy || isempty(E) || ~all(isgraphics(ax)), return; end
        busy = true; c = onCleanup(@() setBusy(false));
        n = numel(E); Bs = cell(1, n); As = Bs; ok = false(1, n); zs = zeros(1, n); vm = zeros(1, n);
        for e = 1:n
            [Bs{e}, As{e}, zs(e), ok(e)] = shown(e);
            x = Bs{e}(Bs{e} > 0); vm(e) = max(pctl(x, 99.5), eps);
        end
        if startsWith(ddScale.Value, 'common'), vm(:) = max(vm); end
        t0 = firstTime();
        for e = 1:n
            v = max(spMax.Value * vm(e), eps);
            Bn = min(Bs{e} / v, 1);
            hB(e).CData = repmat(As{e}.^0.7, [1 1 3]);
            hO(e).CData = Bs{e};
            hO(e).AlphaData = spA.Value * Bn .* (Bn > spThr.Value);
            caxis(ax(e), [0 v]); colormap(ax(e), feval(ddCm.Value, 256));
            if isnan(E(e).start), ts = 'time unknown';
            else, ts = sprintf('%s - %s  (+%.1f min)', tstr(E(e).start, 'HH:MM:SS'), tstr(E(e).stop, 'HH:MM:SS'), (tmid(e) - t0)*1440); end
            if ok(e), zt = sprintf('DMI slice %d/%d', zs(e), E(e).nSl); else, zt = 'no DMI slice here'; end
            title(ax(e), {sprintf('#%d %s', e, E(e).label), sprintf('%s | %s', ts, zt)}, ...
                  'Interpreter', 'none', 'FontSize', 9, 'FontWeight', 'normal');
            [px, py] = roiPix(e);
            hR(e).XData = px; hR(e).YData = py;
        end
        if offLim(1) == offLim(2), lbS.Text = 'single DMI slice';
        else, lbS.Text = sprintf('DMI slice offset from the slice nearest the 1H plane: %+d', off); end
        drawCourse();
    end

    function setBusy(v), busy = v; end

%% ---------------- ROI ----------------
    function drawROI()
        if isempty(E), return; end
        title(ax(1), 'Draw the ROI on this panel: click the corners, double-click to close', 'Color', [0.8 0 0]);
        try
            h = drawpolygon(ax(1), 'Color', 'w');
        catch err
            uialert(fig, err.message, 'Draw ROI'); draw(); return
        end
        if ~isvalid(h) || size(h.Position, 1) < 3, try, delete(h); catch, end, draw(); return; end
        xy = h.Position; delete(h);
        g = geoOf(1);
        if isempty(g)
            roiP = [xy(:,1).'; xy(:,2).'; nan(1, size(xy,1))];   % pixel coordinates only
            roiNote = '(old result without 1H geometry: ROI copied in pixel coordinates)';
        else
            roiP = g.ipp + g.r*((xy(:,1).'-1)*g.ps(2)) + g.c*((xy(:,2).'-1)*g.ps(1));
            roiNote = '';
        end
        draw();
    end

    function clearROI(), roiP = []; draw(); end

    function setROIpix(xy)
        % ROI polygon [K x 2] (x = column, y = row) in the 1H pixels of scan 1
        g = geoOf(1);
        roiP = g.ipp + g.r*((xy(:,1).'-1)*g.ps(2)) + g.c*((xy(:,2).'-1)*g.ps(1)); roiNote = '';
        draw();
    end

    function g = geoOf(e)
        g = [];
        if isempty(E(e).geo), return; end
        z = E(e).z0 + off; a = min(max(z, 1), numel(E(e).geo));
        if size(E(e).ov.anat, 3) == 1, a = 1; end
        g = E(e).geo(a);
    end

    function [px, py] = roiPix(e)
        px = NaN; py = NaN;
        if isempty(roiP), return; end
        if all(isnan(roiP(3,:)))
            px = roiP(1,:); py = roiP(2,:);
        else
            g = geoOf(e);
            if isempty(g), return; end
            d = roiP - g.ipp;
            px = (g.r.'*d)/g.ps(2) + 1; py = (g.c.'*d)/g.ps(1) + 1;
        end
        px = [px px(1)]; py = [py py(1)];
    end

    function [T, Vm, Vs, N] = roiStats()
        % ROI mean / SD of every species for every scan (current slice offset / phase)
        n = numel(E); nmAll = ddSp.Items; nS = numel(nmAll);
        T = nan(n, 1); Vm = nan(n, nS); Vs = Vm; N = zeros(n, 1);
        t0 = firstTime();
        for e = 1:n
            if ~isnan(t0), T(e) = (tmid(e) - t0)*1440; end
            [px, py] = roiPix(e);
            if all(isnan(px)), continue; end
            H = size(E(e).ov.anat, 1); W = size(E(e).ov.anat, 2);
            m = poly2mask(px, py, H, W); N(e) = nnz(m);
            for s = 1:nS
                [B, ~, ~, ok] = shown(e, nmAll{s});
                if ok && N(e) > 0, Vm(e, s) = mean(B(m)); Vs(e, s) = std(B(m)); end
            end
        end
    end

    function drawCourse()
        cla(axT);
        if isempty(roiP)
            title(axT, 'Draw an ROI to plot the ROI mean of every species against scan time', 'FontWeight', 'normal');
            return
        end
        [T, Vm, Vs] = roiStats();
        x = T; xl = 'minutes after the first scan (mid-scan time)';
        if all(isnan(x)), x = (1:numel(E)).'; xl = 'scan # (scan times unknown)'; end
        hold(axT, 'on'); cols = lines(size(Vm, 2)); h = gobjects(1, size(Vm, 2));
        for s = 1:size(Vm, 2)
            lw = 1.2 + 1.3*strcmp(ddSp.Items{s}, ddSp.Value);
            h(s) = errorbar(axT, x, Vm(:,s), Vs(:,s), '-o', 'Color', cols(s,:), 'LineWidth', lw, 'MarkerFaceColor', cols(s,:));
        end
        hold(axT, 'off'); grid(axT, 'on');
        legend(axT, h, ddSp.Items, 'Location', 'eastoutside', 'Interpreter', 'none');
        xlabel(axT, xl); ylabel(axT, 'ROI mean +- SD (map units)');
        title(axT, sprintf('ROI time course, slice offset %+d, cardiac phase %s %s', off, ddPh.Value, roiNote), 'FontWeight', 'normal');
        if numel(x) > 1 && all(isfinite(x)), xlim(axT, [min(x) max(x)] + [-1 1]*max(1, 0.05*(max(x) - min(x)))); end
    end

    function exportCSV()
        if isempty(roiP), uialert(fig, 'Draw an ROI first.', 'Export'); return; end
        [f, p] = uiputfile('*.csv', 'ROI time course', 'DMI_compare_ROI.csv');
        figure(fig);
        if isequal(f, 0), return; end
        [T, Vm, Vs, N] = roiStats();
        fid = fopen(fullfile(p, f), 'w');
        if fid < 0, uialert(fig, 'Cannot write the file.', 'Export'); return; end
        fprintf(fid, 'scan,label,start,stop,min_after_first,slice_offset,cardiac_phase,roi_pixels');
        for s = 1:numel(ddSp.Items), fprintf(fid, ',%s_mean,%s_sd', ddSp.Items{s}, ddSp.Items{s}); end
        fprintf(fid, '\n');
        for e = 1:numel(E)
            fprintf(fid, '%d,"%s",%s,%s,%.2f,%d,%s,%d', e, E(e).label, tstr(E(e).start, 'yyyy-mm-dd HH:MM:SS'), ...
                    tstr(E(e).stop, 'yyyy-mm-dd HH:MM:SS'), T(e), off, ddPh.Value, N(e));
            fprintf(fid, ',%g,%g', [Vm(e,:); Vs(e,:)]);
            fprintf(fid, '\n');
        end
        fclose(fid);
    end
end

function s = tstr(t, fmt)
if isnan(t), s = '?'; elseif t < 7e5, s = datestr(t, 'HH:MM:SS'); else, s = datestr(t, fmt); end
end

function v = pctl(x, p)
x = sort(x(isfinite(x(:))));
if isempty(x), v = 0; return; end
v = x(max(1, min(numel(x), round(p/100*numel(x)))));
end
