function [cfg] = plotFTstats_TEM(cfg)
%PLOTFTSTATS_TEM visualizes multiple stat measures for comparison
%
%   cfg must contain:
%     inputfile = cell array of strings, with each row corresponding to a
%                 statistical metric and each column corresponding to an
%                 experimental phase to be concatenated along the time dimension
%     metrics   = names for each row
%     phases    = names for each column
%
% written 5/8/18 by Teresa E. Madsen, Ph.D.

%% check inputs / assign defaults

if nargin ~= 1 || isempty(cfg) || ~isstruct(cfg) || ~isfield(cfg,'inputfile')
  error('cfg.inputfile is required - see help')
end

%% load inputfiles, append phases over time, & arrange stats into 1 matrix

stat = struct;
for m = 1:size(cfg.inputfile,1)
  cfg_tmp = [];
  cfg_tmp.inputfile = cfg.inputfile(m,:);
  tmp = ft_appendtimelock(cfg_tmp);
  dimtok = split(tmp.dimord,'_');
  tmp_prop = destruct_TEM(tmp);
    if ndims(tmp.(fields{f})) ~= numel(dimtok)
      if ~isfield(stat,fields{f})
        % add field to output as is
        stat.(fields{f}) = tmp.(fields{f});
      elseif isequal(stat.(fields{f}),tmp.(fields{f}))
        % leave it alone
      else
        % rename & add
        stat.([fields{f} '_' metric{m}]) = tmp.(fields{f});
      end
    elseif size(tmp.(fields{f})) 
  fdim = structfun(@ndims,tmp);
  fsiz = structfun(@size,tmp,'UniformOutput',false);
end

end

