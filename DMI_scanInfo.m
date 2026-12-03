function s = DMI_scanInfo(tw)
% s = DMI_scanInfo(tw)      tw = mapVBVD twix object (or a .dat file name)
% Scan time and centre frequency from a Siemens twix file:
%   s.protocol   protocol name
%   s.start      acquisition start (datenum): date from FrameOfReference +
%                first ADC timestamp (2.5 ms ticks after midnight)
%   s.stop       last ADC timestamp
%   s.duration   [s]
%   s.f0         RF centre frequency [Hz]
%   s.nucleus    e.g. '2H', '1H'
%   s.text       one-line summary for display
%
% Jie Xiang, Yale MRRC

if ischar(tw) || isstring(tw)
    tw = mapVBVD(char(tw)); if iscell(tw), tw = tw{end}; end
end
if iscell(tw), tw = tw{end}; end
H = tw.hdr;
s = struct('protocol', '', 'start', NaN, 'stop', NaN, 'duration', NaN, 'f0', NaN, 'nucleus', '', 'text', '');

try, s.protocol = H.Config.ProtocolName; catch
    try, s.protocol = H.MeasYaps.tProtocolName; catch, end
end
s.protocol = strtrim(strrep(char(s.protocol), '"', ''));

try, s.f0 = double(H.MeasYaps.sTXSPEC.asNucleusInfo{1}.lFrequency); catch
    try, s.f0 = double(H.Dicom.lFrequency); catch, end
end
try, s.nucleus = strrep(char(H.MeasYaps.sTXSPEC.asNucleusInfo{1}.tNucleus), '"', ''); catch, end

day = NaN;
for f = {'tFrameOfReference', 'FrameOfReference'}
    for sec = {'Meas', 'Config', 'Dicom'}
        try
            t = regexp(char(H.(sec{1}).(f{1})), '\.(20\d{6})\d{6}', 'tokens', 'once');
            if ~isempty(t), day = datenum(t{1}, 'yyyymmdd'); break; end
        catch
        end
    end
    if ~isnan(day), break; end
end
try
    ts = double(tw.image.timestamp) * 2.5e-3;          % s after midnight
    if ~isnan(day)
        s.start = day + min(ts)/86400;
        s.stop  = day + max(ts)/86400;
        if s.stop < s.start, s.stop = s.stop + 1; end  % across midnight
    else
        s.start = min(ts)/86400; s.stop = max(ts)/86400;
    end
    s.duration = (s.stop - s.start) * 86400;
catch
end
s.text = scanText(s);
end

function t = scanText(s)
if isnan(s.start)
    tt = 'scan time unknown';
elseif s.start > 7e5
    tt = sprintf('%s - %s (%s)', datestr(s.start, 'yyyy-mm-dd HH:MM:SS'), datestr(s.stop, 'HH:MM:SS'), durText(s.duration));
else
    tt = sprintf('%s - %s (%s)', datestr(s.start, 'HH:MM:SS'), datestr(s.stop, 'HH:MM:SS'), durText(s.duration));
end
t = sprintf('%s  |  %s  |  f0 = %.6f MHz', s.protocol, tt, s.f0/1e6);
% (tNucleus is not shown: the DMI protocols carry a wrong nucleus label, f0 is what was used)
end

function t = durText(d)
if d < 90, t = sprintf('%.1f s', d); else, t = sprintf('%.1f min', d/60); end
end
