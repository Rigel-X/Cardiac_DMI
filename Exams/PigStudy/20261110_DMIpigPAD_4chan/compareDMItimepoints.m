function compareDMItimepoints(files, labels, opts)
% compareDMItimepoints  Rows = time points, columns = metabolites (+ optional ratio)
%
%   compareDMItimepoints({'DMI_t0.mat','DMI_t1.mat','DMI_t2.mat'}, ...
%                        {'baseline','60 min','120 min'}, opts)
%
%   files  : result files saved by DMI_pipeline (need maps1H, A, cfg)
%   labels : row labels (default 't1','t2',...)
%   opts (optional):
%     .scaleMode : 'perSpecies' (same scale for one metabolite across all
%                  time points, default) | 'global' (one scale for everything)
%     .scale     : color max = scale * max                       (default 1.0)
%     .ovMax     : fixed color max per species, e.g. [2.5 1 1]   (overrides scale)
%     .thresh    : transparent below this fraction of color max  (default 0.25)
%     .alpha     : overall overlay opacity                       (default 0.7)
%     .crop      : [rowStart rowEnd colStart colEnd] on 1H grid  (default full)
%     .species   : indices of metabolites to show                (default all)
%     .ratio     : [a b] adds a column map_a / map_b, e.g. [2 3] (default none)

nT = numel(files);
if nargin < 2 || isempty(labels), labels = arrayfun(@(i) sprintf('t%d',i), 1:nT, 'uni', 0); end
if nargin < 3, opts = struct; end
opts = setdef(opts, 'scaleMode', 'perSpecies');
opts = setdef(opts, 'scale',  1.0);
opts = setdef(opts, 'ovMax',  []);
opts = setdef(opts, 'thresh', 0.25);
opts = setdef(opts, 'alpha',  0.7);
opts = setdef(opts, 'crop',   []);
opts = setdef(opts, 'species', []);
opts = setdef(opts, 'ratio',  []);

% ---- load ----
R = cell(1, nT);
for t = 1:nT
    R{t} = load(files{t}, 'maps1H', 'A', 'cfg');
    if ~isempty(opts.crop)
        c = opts.crop;
        R{t}.A = R{t}.A(c(1):c(2), c(3):c(4));
        R{t}.maps1H = cellfun(@(m) m(c(1):c(2), c(3):c(4)), R{t}.maps1H, 'uni', 0);
    end
end
names = R{1}.cfg.species(:,1).';
sp = opts.species; if isempty(sp), sp = 1:numel(names); end
nS = numel(sp);

% ---- color scale, shared across time points ----
mx = zeros(nT, nS);
for t = 1:nT
    for j = 1:nS, mx(t,j) = max(R{t}.maps1H{sp(j)}(:)); end
end
if ~isempty(opts.ovMax)
    vmax = opts.ovMax(:).';
elseif strcmp(opts.scaleMode, 'global')
    vmax = repmat(opts.scale * max(mx(:)), 1, nS);
else
    vmax = opts.scale * max(mx, [], 1);
end

% ---- ratio maps (masked where denominator is small) ----
hasRatio = ~isempty(opts.ratio);
if hasRatio
    a = opts.ratio(1); b = opts.ratio(2);
    rat = cell(1, nT);
    dmax = max(cellfun(@(r) max(r.maps1H{b}(:)), R));
    for t = 1:nT
        den = R{t}.maps1H{b};
        rat{t} = R{t}.maps1H{a} ./ (den + eps);
        rat{t}(den < opts.thresh * dmax) = 0;
    end
    allr = cell2mat(cellfun(@(x) x(x>0), rat, 'uni', 0).');
    rmax = prctile(allr, 98);
end

% ---- plot ----
nC = nS + hasRatio;
figure('Name', 'DMI time points', 'Color', 'w');
tiledlayout(nT, nC, 'TileSpacing', 'compact', 'Padding', 'compact');
for t = 1:nT
    for j = 1:nS
        nexttile;
        showOverlay(R{t}.A, R{t}.maps1H{sp(j)}, vmax(j), opts.thresh, opts.alpha);
        if t == 1, title(names{sp(j)}, 'FontSize', 12); end
        if j == 1, ylabel(labels{t}, 'FontSize', 12, 'FontWeight', 'bold', 'Visible', 'on'); end
        if t == nT, colorbar('southoutside'); end
    end
    if hasRatio
        nexttile;
        showOverlay(R{t}.A, rat{t}, rmax, 0, opts.alpha);
        if t == 1, title(sprintf('%s / %s', names{a}, names{b}), 'FontSize', 12); end
        if t == nT, colorbar('southoutside'); end
    end
end
end

% ======================= helpers =======================
function opts = setdef(opts, f, v)
if ~isfield(opts, f) || isempty(opts.(f)), opts.(f) = v; end
end

function showOverlay(A, B, vmax, thr, alpha)
imshow(repmat(mat2gray(A).^0.7, [1 1 3])); hold on
Bn = min(B / vmax, 1);
h = imshow(min(B, vmax), [0 vmax]); colormap(gca, jet);   % colorbar in real units
set(h, 'AlphaData', alpha * Bn .* (Bn > thr));
axis on; set(gca, 'XTick', [], 'YTick', []); box off; hold off
end
