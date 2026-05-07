function S = preprocessFP(FP, sr)
% preprocessFP  Motion-correct and downsample a fiber photometry recording.
%
%   Inputs:
%     FP  - raw matrix [time, 405, 465, ...]  (with or without header row)
%     sr  - desired output sample rate (frames/sec)
%
%   Output:
%     S   - struct with fields: time, f405, f465, dF, dFF

% --- Remove header row if first timestamp is non-numeric / zero ----------
if FP(1,1) == 0 || isnan(FP(1,1))
    FP = FP(2:end, :);
end

% --- Trim edge artifacts (comment explains magic numbers) ----------------
% First ~0.5 s and last ~1.3 s are prone to LED stabilization artifacts
% at typical ~39 Hz acquisition; adjust if your hardware differs.
FP = FP(20:end-50, :);

% --- Compute actual sample rate from timestamps --------------------------
actual_sr = 1 / mean(diff(FP(:,1)));

% --- Low-pass filter at 2 Hz (remove heartbeat / high-freq noise) --------
[b, a] = butter(2, 2 / (actual_sr / 2), 'low');
f465 = filtfilt(b, a, FP(:,3));
f405 = filtfilt(b, a, FP(:,2));

% --- Resample to target sr using rational approximation ------------------
% rat() avoids rounding errors from round(actual_sr); tol of 1e-4 is tight
% enough for typical 39-40 Hz systems without producing huge p/q integers.
[p, q] = rat(sr / actual_sr, 1e-4);
f465 = resample(f465, p, q);
f405 = resample(f405, p, q);

% --- Mask edge artifacts introduced by resampling filter -----------------
edge = 10;
f465([1:edge, end-edge+1:end]) = NaN;
f405([1:edge, end-edge+1:end]) = NaN;

% --- Linear regression motion correction (isosbestic 405 -> 465) ---------
idx = ~isnan(f405) & ~isnan(f465);

% Sanity check: warn if fit quality is poor
fit_vals = polyfit(f405(idx), f465(idx), 1);
f405_fit = fit_vals(1) .* f405 + fit_vals(2);

% Check correlation as a QC flag
r = corrcoef(f405(idx), f465(idx));
if r(1,2) < 0.6
    warning('preprocessFP: low 405/465 correlation (r=%.2f). Check isosbestic channel.', r(1,2));
end

% Check for near-zero or negative fitted values that would corrupt dFF
if any(f405_fit(idx) <= 0)
    warning('preprocessFP: f405_fit has non-positive values. dFF may be unreliable.');
end

% --- Compute dF and dFF --------------------------------------------------
dF   = f465 - f405_fit;
dFF  = (f465 - f405_fit) ./ f405_fit;

% --- Trim to 5 minutes ---------------------------------------------------
max_frames = 5 * 60 * sr;
if length(dFF) > max_frames
    f405     = f405(1:max_frames);
    f465     = f465(1:max_frames);
    f405_fit = f405_fit(1:max_frames);
    dF       = dF(1:max_frames);
    dFF      = dFF(1:max_frames);
end

% --- Build time vector (exact 1/sr spacing, starts at 0) -----------------
time = (0:length(dFF)-1)' / sr;

% --- Package output ------------------------------------------------------
S.time    = time;
S.f405    = f405;
S.f465    = f465;
S.f405_fit = f405_fit;
S.dF      = dF;
S.dFF     = dFF;
S.actual_sr = actual_sr;
S.r405_465  = r(1,2);   % store QC metric

end