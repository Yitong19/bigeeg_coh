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
% Preprocessing of the behavioral data and parameter extraction

clear; clc;

indir  = 'C:\Users\yitong_z\Documents\BIGEEG\data\BIDS';
outdir = 'C:\Users\yitong_z\Documents\BIGEEG\data\preprocessed';
% if ~exist(outdir,'dir')
%     mkdir(outdir);
% end

subjects = dir(fullfile(indir, 'sub-*'));
subjects = subjects([subjects.isdir]);

for subindx = 1:length(subjects)

    subID = subjects(subindx).name;
    fprintf('\nProcessing %s\n',subID);

    behDir = fullfile(indir,subID,'beh');


end

































