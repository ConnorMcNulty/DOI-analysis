clear

Folder = 'Results/';              % folder to save into (must exist, or create it)

sr = 30;                          % Set your down-sampling rate, frames per second (39 to match camera)
win = 5*sr;                       % Frames before and after event (not the sum of b&after)
sig_crit = 2;                     % z-score criteria for transient events

DOImatlabCM                       % data wrangle, preprocessFP, plot BL and post IP figures, transient peak freq
FP_HTR_psth                       % Event lock traces to head twitch responses

save(fullfile(Folder, expname));  % save workspace to experiment folder