function frames2gif(frames,filename,play_dir,delay_time)
%==================================================================================================================================%
% frames2gif.m: Convert an array of MatLab frames into a GIF (v0.3.1.1)
%==================================================================================================================================%
% Version history:
%   version 0.1 (28/08/2025) - Creation
%       author: EYG
%   version 0.2 (02/09/2025) - Removal of the backward option and correction of the playing direction (it was previously going 
%       author: EYG             forward-backward-forward-forward for the infinite option)
%   version 0.3 (26/11/2025) - Put back the option for the "Fwd", "Bwd" and "Round" play directions (and correction of the previous
%       author: EYG             bug of the "Infinite" option). "Fwd" is now the default play direction.
%   version 0.3.1 (25/11/2026) - Add a "loop" option to loop over all frames, then restart from the first.
%       contrib: EYG
%   version 0.3.1.1 (19/12/2026) - Bug fix, the Fwd, Bwd and Round options previously played the gif twice.
%       contrib: EYG
%==================================================================================================================================%
% args:
%   frames:     Array of frames
%   filename:   Specify the filename of the GIF file 
%                   (optional argument, default: 'ReactionRendering')
%   play_dir:   Playing direction of the GIF. Possible choices are 'Fwd', 'Bwd', 'Round', 'Infinite' 
%                   (optional argument, default: 'Fwd')
%   delay_time: time delay between each frame in the GIF file
%                   (optional argument, default: 0.05)
%==================================================================================================================================%
% Check existence of optional arguments
if ~exist('filename','var')
    filename='ReactionRendering';
end
if ~exist('play_dir','var')
    play_dir='infinite';
end
if ~exist('delay_time','var')
    delay_time=0.05;
end

% Convert frames to indexed images
for p=1:length(frames)
    [img{p},c_map{p}]=rgb2ind(frame2im(frames(p)),256);
end

gifcount=0;
% set count of GIF repetition
if strcmpi(play_dir,'Infinite')
    gifcount=inf;
    list_idx=[linspace(2,length(frames),length(frames)-1) linspace(length(frames)-1,1,length(frames)-1)];
    imwrite(img{1},c_map{1},[filename,'.gif'],'gif','LoopCount',gifcount,'DelayTime',delay_time)
elseif strcmpi(play_dir,'loop')
    gifcount=inf;
    list_idx=1:length(frames);
    imwrite(img{1},c_map{1},[filename,'.gif'],'gif','LoopCount',gifcount,'DelayTime',delay_time)
elseif strcmpi(play_dir,'round')
    list_idx=[linspace(2,length(frames),length(frames)-1) linspace(length(frames)-1,1,length(frames)-1)];
    imwrite(img{1},c_map{1},[filename,'.gif'],'gif','LoopCount',gifcount,'DelayTime',delay_time)
elseif strcmpi(play_dir,'Bwd')
    list_idx=[linspace(length(frames)-1,1,length(frames)-1)];
    imwrite(img{end},c_map{end},[filename,'.gif'],'gif','LoopCount',gifcount,'DelayTime',delay_time)
else % 'Fwd' is the default option
    list_idx=[linspace(2,length(frames),length(frames)-1)];
    imwrite(img{1},c_map{1},[filename,'.gif'],'gif','LoopCount',gifcount,'DelayTime',delay_time)
end

% write indexed images to GIF file
for p=list_idx
    imwrite(img{p},c_map{p},[filename,'.gif'],'gif','WriteMode','append','DelayTime',delay_time)
end