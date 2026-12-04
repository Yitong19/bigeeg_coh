% ========================================================================
% This file is part of BIGEEG project
% 
% Free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
% 
% This code is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%  
% Copyright (C) 2026 CNRS - Aix-Marseille Université
%
% ========================================================================
% This software was developed by
%       Yitong Zuo (Aix-Marseille Université)
% ------------------------------------------------------------------------
%
% DESCRIPTION : 
% Independent components' rejection

clear; clc;

addpath('C:\Users\yitong_z\Documents\MATLAB\fieldtrip-20250107');
addpath('C:\Users\yitong_z\Documents\MATLAB\eeglab2026.1.0');
ft_defaults;

indir = 'C:\Users\yitong_z\Documents\BIGEEG\data\preprocessed';

subjects = dir(fullfile(indir, 'sub-*'));
subjects = subjects([subjects.isdir]);

eeglab nogui;

% Screening parameters
nTop = 3;
targetClasses = {'Eye','Heart','Muscle'};

% Figure display config (in the lab)
monitors = get(groot,'MonitorPositions');
monitorID = 2;

for subindx = 1:length(subjects)

    subID = subjects(subindx).name;
    fprintf('\nProcessing %s\n',subID);
    subOutDir = fullfile(indir, subID);
    
    % Load ICA decomposition and associated information
    load(fullfile(subOutDir,[subID '_ICA.mat']),'compICA','nIC','badMask','elecEEG');
    
    % Load continuous ICA-filtered EEG
    load(fullfile(subOutDir,[subID '_ICAdata.mat']),'data_ica');

    %% IC rejection with ICLabel (Pion-Tonachini et al., 2019)
    % Construct temporary EEGLAB structure
    X = double(data_ica.trial{1});
    Fs = data_ica.fsample;

    EEG = eeg_emptyset;

    EEG.setname = subID;
    EEG.data = X-mean(X,2);
    EEG.srate = Fs;
    EEG.nbchan = size(X,1);
    EEG.pnts = size(X,2);
    EEG.trials = 1;
    EEG.xmin = 0;
    EEG.xmax = (EEG.pnts-1)/Fs;
    EEG.ref = 'average';

    % Add electrode locations
    eeglabDir = fileparts(which('eeglab.m'));
    locFile = fullfile(eeglabDir,'functions','supportfiles','Standard-10-5-Cap385.sfp');
    templateLocs = readlocs(locFile);
    [~,order] = ismember(lower(string(data_ica.label)),lower(string({templateLocs.labels})));
    EEG.chanlocs = templateLocs(order);

    % Import existing Picard decomposition
    EEG.icaweights = double(compICA.unmixing);
    EEG.icasphere = eye(EEG.nbchan);
    EEG.icawinv = double(compICA.topo);
    EEG.icachansind = 1:EEG.nbchan;
    EEG = eeg_checkset(EEG);

    % Compute IC time series
    EEG.icaact = EEG.icaweights*EEG.data;

    % Apply ICLabel
    EEG = iclabel(EEG,'default');
    P = double(EEG.etc.ic_classification.ICLabel.classifications);
    classes = EEG.etc.ic_classification.ICLabel.classes;

    % Display probabilities
    ICtable = array2table(P,'VariableNames',matlab.lang.makeValidName(classes));
    ICtable = addvars(ICtable,(1:nIC)','Before',1,'NewVariableNames','IC');
    % disp(ICtable);

    % Select candidate artifact ICs
    [~,classIdx] = ismember(targetClasses,classes);
    candidateIC = [];
    
    for iClass = 1:length(targetClasses)
        prob = P(:,classIdx(iClass));

        % Rank components by probability
        [~,sortedIC] = sort(prob,'descend');
  
        % Select the three highest-scoring ICs
        topIC = sortedIC(1:min(nTop,nIC));
    
        % Combine candidates without duplicates
        candidateIC = union(candidateIC,topIC(:));    
    end

    % Compute strongest physiological artifact score
    [artifactScore,artifactType] = max(P(:,classIdx),[],2);    
    typeNames = string(targetClasses(artifactType));    
    ICtable.ArtifactScore = artifactScore;
    ICtable.ArtifactType = typeNames(:);   
    ICtable.Candidate = ismember((1:nIC)',candidateIC);
    
    % Sort candidate components by probability
    candidateTable = ICtable(ICtable.Candidate,:);
    candidateTable = sortrows(candidateTable,'ArtifactScore','descend');  
    candidateIC = candidateTable.IC; 
    % disp(candidateTable);

    % Save automatic classification
    writetable(ICtable,fullfile(subOutDir,[subID '_ICLabel.tsv']),'FileType','text','Delimiter','\t');

    %% Initialize or reload manual ICA decisions
    manualFile = fullfile(subOutDir,[subID '_ICManual.tsv']);
    ICtable.ManualDecision = repmat("NotScreened",nIC,1);  
    ICtable.ManualDecision(candidateIC) = "Pending";
    
    if isfile(manualFile)
        % Load existing manual decisions
        previousTable = readtable(manualFile, ...
            'FileType','text', ...
            'Delimiter','\t', ...
            'TextType','string');
    
        % Recover previous decisions
        ICtable.ManualDecision = string(previousTable.ManualDecision);
        fprintf('Previous manual decisions loaded.\n');  
    else
        % Create new manual decision file
        writetable(ICtable,manualFile,'FileType','text','Delimiter','\t');
    end
    
    % Identify components still requiring inspection
    remainingIC = ...
        ICtable.ManualDecision(candidateIC) == "Pending" | ...
        ICtable.ManualDecision(candidateIC) == "Uncertain";
    
    % Skip participant if all candidates have been resolved
    if ~any(remainingIC)
    
        fprintf('%s: IC inspection already completed.\n',subID);
        continue;
    
    end

    %% Visualization of candidate ICs
    S = double(EEG.icaact);
    A = double(compICA.topo);
    t = data_ica.time{1};
    
    windowSec = 10;
    win = round(windowSec*Fs);
    
    nWin = floor(size(S,2)/win);

    % Identify windows without previously flagged artifacts
    maskWindows = reshape(badMask(1:nWin*win),win,nWin);
    validWin = ~any(maskWindows,1);
    
    iCandidate = find(remainingIC,1,'first');

    while iCandidate <= numel(candidateIC)
        ic = candidateIC(iCandidate);
        signal = S(ic,:);
    
        % Find a representative high-activity window
        signalWindows = reshape(signal(1:nWin*win),win,nWin);
        winRMS = sqrt(mean(signalWindows.^2,1));
        winRMS(~validWin) = -Inf;
        [~,bestWin] = max(winRMS);
        idx = (bestWin-1)*win+(1:win);
  
        % Compute PSD across clean windows
        [pxx,f] = pwelch(signalWindows(:,validWin),round(2*Fs),round(Fs),[],Fs);
        pxx = mean(pxx,2);
    
        % Find electrodes most affected by this IC
        [~,chanOrder] = sort(abs(A(:,ic)),'descend');
        selectedChan = chanOrder(1:min(2,numel(chanOrder)));
    
        % Create individual diagnostic figure
        fig = figure('Color','w', ...
            'Name',sprintf('%s - IC %d',subID,ic), ...
            'WindowStyle','normal', ...
            'Units','pixels', ...
            'Position',monitors(monitorID,:));
        fig.WindowState = 'maximized';
    
        % Panel 1: scalp topography
        subplot(3,2,1);  
        topoplot(A(:,ic),EEG.chanlocs,'electrodes','on');
        title(sprintf('IC %d: %s (%.1f%%)',ic,char(ICtable.ArtifactType(ic)),100*artifactScore(ic)));
        colorbar;
    
        % Panel 2: power spectral density
        subplot(3,2,2);
        plot(f,10*log10(pxx+eps),'k');
        xlim([1 min(100,Fs/2)]);
        xlabel('Frequency (Hz)');
        ylabel('PSD (dB/Hz)');
        title('Power spectrum');
        grid on;
    
        % Panel 3: continuous IC activity
        axIC = subplot(3,2,[3 4]);
        plot(t(idx),signal(idx),'k');
        xlabel('Time (s)');
        ylabel('IC amplitude');
        title('Independent component time series');
        xlim([t(idx(1)) t(idx(end))]);

        % Panel 4: IC versus contributing EEG channels
        axEEG = subplot(3,2,[5 6]);
        plot(t(idx),zscore(signal(idx)),'k','LineWidth',1.2);
        hold on;
        legendText = {sprintf('IC %d',ic)};

        for j = 1:numel(selectedChan)
            ch = selectedChan(j);
            plot(t(idx),zscore(X(ch,idx))+6*j);
            legendText{end+1} = data_ica.label{ch};
        end
    
        xlabel('Time (s)');
        ylabel('Standardized amplitude + offset');
        legend(legendText,'Location','northoutside','Orientation','horizontal');
        title('Comparison with EEG channels');
        xlim([t(idx(1)) t(idx(end))]);
        sgtitle(sprintf('%s | IC %d | Eye %.1f%% | Heart %.1f%% | Muscle %.1f%%', ...
            subID,ic, ...
            100*P(ic,classIdx(1)), ...
            100*P(ic,classIdx(2)), ...
            100*P(ic,classIdx(3))));

        % Synchronize the time axes
        linkaxes([axIC,axEEG],'x');
        
        % Ensure identical horizontal positioning
        axEEG.Position(1) = axIC.Position(1);
        axEEG.Position(3) = axIC.Position(3);

        set(fig,'Name',sprintf( ...
            '%s | IC %d (%d/%d) | Current decision: %s', ...
            subID,ic,iCandidate,numel(candidateIC), ...
            char(ICtable.ManualDecision(ic))));
       
        %% Interactive manual decision
        % Initialize the figure's decision
        set(fig,'UserData','Pending');
        % Keep button
        uicontrol('Parent',fig, ...
            'Style','pushbutton', ...
            'String','Keep IC', ...
            'Units','normalized', ...
            'Position',[0.18 0.015 0.18 0.045], ...
            'BackgroundColor',[0.75 0.90 0.75], ...
            'FontSize',11, ...
            'FontWeight','bold', ...
            'Callback',@(~,~) set(fig,'UserData','Keep'));

        % Reject button
        uicontrol('Parent',fig, ...
            'Style','pushbutton', ...
            'String','Reject IC', ...
            'Units','normalized', ...
            'Position',[0.41 0.015 0.18 0.045], ...
            'BackgroundColor',[0.95 0.70 0.70], ...
            'FontSize',11, ...
            'FontWeight','bold', ...
            'Callback',@(~,~) set(fig,'UserData','Reject'));

        % Uncertain button
        uicontrol('Parent',fig, ...
            'Style','pushbutton', ...
            'String','Uncertain', ...
            'Units','normalized', ...
            'Position',[0.64 0.015 0.18 0.045], ...
            'BackgroundColor',[0.95 0.85 0.60], ...
            'FontSize',11, ...
            'FontWeight','bold', ...
            'Callback',@(~,~) set(fig,'UserData','Uncertain'));

        % Previous IC button
        uicontrol('Parent',fig, ...
            'Style','pushbutton', ...
            'String','Previous IC', ...
            'Units','normalized', ...
            'Position',[0.01 0.015 0.15 0.045], ...
            'FontSize',11, ...
            'Callback',@(~,~) set(fig,'UserData','Previous'));
        
        % Wait until a decision is made or figure is closed
        waitfor(fig,'UserData');
        
        % Stop the script if figure is manually closed
        if ~isgraphics(fig)      
            fprintf('\nInspection interrupted. Progress saved.\n');
            return;       
        end
        
        % Retrieve the selected action
        decision = string(get(fig,'UserData'));        
        delete(fig);
        
        % Return to previous IC without changing current decision
        if decision == "Previous"        
            iCandidate = max(1,iCandidate-1);
            continue;        
        end
        
        % Record manual decision
        ICtable.ManualDecision(ic) = decision;      
        fprintf('%s | IC %d | Decision: %s\n', ...
            subID,ic,char(decision));
        
        % Save progress after each component
        writetable(ICtable,manualFile, ...
            'FileType','text','Delimiter','\t');
        
        % Proceed to next IC
        iCandidate = iCandidate+1;
    end
end



























































