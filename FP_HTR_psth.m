% FP_HTR_psth.m
% Event-lock z-scored photometry to head twitch responses (HTR) scored in BORIS.
% Runs after DOImatlabCM — requires DATA struct and sr in workspace.
%
% BORIS file format expected:
%   Column 1: time (seconds)
%   Column 2: binary (1 = HTR onset, 0 = no event)
%
% Naming convention: BORIS files match photometry CSVs (e.g. M01_DOI1_pldrnDOI.csv)
% BORIS files should be placed in a 'boris/' subfolder.

disp('FP_HTR_psth: Loading BORIS files and extracting peri-event traces');

% --- Parameters ----------------------------------------------------------
win_s     = 5;                      % window half-width in seconds
win_frames = win_s * sr;            % window in frames at downsampled sr
t_psth    = (-win_s : 1/sr : win_s)'; % time vector for PSTH (-5 to +5 s)

boris_dir  = 'boris';
export_rows = 100;                  % rows in exported CSV (downsampled)
t_export   = linspace(-win_s, win_s, export_rows)';

% --- Load BORIS files and extract peri-event windows --------------------
% Separate matrices for session 1 and session 2
HTR_s1_matrix = [];   HTR_s1_ids = {};
HTR_s2_matrix = [];   HTR_s2_ids = {};

for a = 1:length(DATA)
    animal    = DATA(a).id;
    drug_type = DATA(a).group;

    for s = 1:length(DATA(a).session)
        stype = DATA(a).session(s).type;
        snum  = DATA(a).session(s).number;

        % Only process drug sessions
        if ~strcmp(stype, drug_type)
            continue;
        end

        % BORIS naming convention: DOI1_HTR_M01.csv
        boris_pattern = sprintf('%s_%s%d_HTR*.csv', animal, stype, snum);
        boris_files   = dir(fullfile(boris_dir, boris_pattern));

        if isempty(boris_files)
            fprintf('  WARNING: No BORIS file found for %s %s%d — skipping session\n', ...
                animal, stype, snum);
            continue;
        end

        if length(boris_files) > 1
            fprintf('  WARNING: Multiple BORIS files matched for %s %s%d — using first\n', ...
                animal, stype, snum);
        end

        % Load BORIS file
        boris_path = fullfile(boris_dir, boris_files(1).name);
        try
            boris_raw = readmatrix(boris_path);
        catch ME
            fprintf('  ERROR reading %s: %s\n', boris_files(1).name, ME.message);
            continue;
        end

        boris_time   = boris_raw(:, 1);
        boris_events = boris_raw(:, 2);

        % Find HTR onset times (where value == 1)
        htr_times = boris_time(boris_events == 1);

        if isempty(htr_times)
            fprintf('  No HTR events found in %s\n', boris_files(1).name);
            continue;
        end

        fprintf('  %s | %s%d | %d HTR events found\n', ...
            animal, stype, snum, length(htr_times));

        % Get z-scored trace and time for this session
        z = DATA(a).session(s).z;
        t = DATA(a).session(s).time;

        % Extract peri-event windows for this session
        session_traces = [];
        for e = 1:length(htr_times)
            [~, onset_idx] = min(abs(t - htr_times(e)));

            pre_idx  = onset_idx - win_frames;
            post_idx = onset_idx + win_frames;

            if pre_idx < 1 || post_idx > length(z)
                fprintf('    Event at %.1f s skipped — too close to recording edge\n', ...
                    htr_times(e));
                continue;
            end

            window = z(pre_idx:post_idx);
            baseline_mean = mean(window(1:win_frames), 'omitnan');
            window = window - baseline_mean;
            session_traces = [session_traces, window];
        end

        if isempty(session_traces)
            fprintf('  %s %s%d: no valid windows extracted\n', animal, stype, snum);
            continue;
        end

        % Average across events, downsample, store in appropriate matrix
        mean_trace = mean(session_traces, 2);
        mean_ds    = interp1(t_psth, mean_trace, t_export, 'linear');
        mean_ds    = fillmissing(mean_ds, 'linear', 'EndValues', 'nearest');

        if snum == 1
            HTR_s1_matrix(end+1, :) = mean_ds';
            HTR_s1_ids{end+1}       = animal;
        elseif snum == 2
            HTR_s2_matrix(end+1, :) = mean_ds';
            HTR_s2_ids{end+1}       = animal;
        end

        fprintf('  %s %s%d: mean trace computed (%d events)\n', ...
            animal, stype, snum, size(session_traces, 2));
    end
end

% --- Export CSVs ---------------------------------------------------------
function export_htr(matrix, ids, t_export, save_path, label)
    if isempty(matrix)
        fprintf('  No data for %s — skipping\n', label);
        return;
    end
    try
        hdr    = [{'time_s'}, ids];
        tbl    = array2table([t_export, matrix'], 'VariableNames', hdr);
        writetable(tbl, save_path);
        fprintf('  Saved: %s (%d animals)\n', save_path, size(matrix,1));
    catch ME
        fprintf('  ERROR saving %s: %s\n', label, ME.message);
    end
end

export_htr(HTR_s1_matrix, HTR_s1_ids, t_export, ...
    fullfile(Folder, sprintf('%s_HTR_drug1_psth.csv', expname)), 'drug session 1');
export_htr(HTR_s2_matrix, HTR_s2_ids, t_export, ...
    fullfile(Folder, sprintf('%s_HTR_drug2_psth.csv', expname)), 'drug session 2');

disp('FP_HTR_psth complete.');