function [uI, prop, nanI] = findnans_TEM(mat, plt)
% FINDNANS_TEM finds the unique indices of all NaNs in a multidimensional matrix
%   and can plot the distribution over the longest dimension if desired.
%
%     Use as [uI, prop, nanI] = findnans_TEM(mat, plt);
%
%   INPUT:  
%     mat   = a numeric matrix with any number of dimensions
%     plt   = a boolean flag for whether you want a plot or not
%
%   OUTPUTS:
%     uI    = a cell array of the unique indices containing any NaNs along each
%             dimension
%     prop  = a column vector with size [ndims(mat)+1, 1], giving the proportion
%             of elements containing any NaNs along each dim & in the whole mat
%     nanI  = optionally return full list of indices as a matrix with size
%             [sum(isnan(mat(:))) ndims(mat)]
%
% written 4/28/2017 by Teresa E. Madsen, Ph.D.

siz = size(mat);
nanI = cell(size(siz));           % one index per dim per NaN
uI = cell(size(siz));
prop = zeros(numel(siz)+1, 1);   % proportion of each dim & of whole array

nanmat = isnan(mat);              % whole logical array

if nargin < 2
  plt = false;
else
  plt = istrue(plt);
end

if plt
  figure;
  [llen,ldim] = max(siz);
  [~,sdim] = min(siz);
  factor = ceil(llen/100);
  smthoverld = movmean(nanmat,factor,ldim);  % smooth over longest dim (time?)
  smthoversd = mean(smthoverld,sdim);  % avg # of NaNs per shortest dim (ch?)
  switch ldim
    case 1
      plot(downsample(smthoverld-smthoversd,floor(factor/2)))
    case 2
      plot(downsample((smthoverld-smthoversd)',floor(factor/2)))
    case 3
      meanoverld = mean(nanmat,ldim);
      meanoversd = mean(meanoverld,sdim);
      subplot(2,1,1); imagesc(meanoverld-meanoversd); colormap(jet); colorbar
      subplot(2,1,2); plot(downsample(squeeze(smthoversd)',floor(factor/2)))
    otherwise
      error('not fully implemented yet')
  end
end

[nanI{:}] = ind2sub(siz, find(nanmat(:)));  % deal indices into cells
nanI = [nanI{:}];   % concatenate cells into matrix

for d = 1:numel(uI)
  uI{d} = unique(nanI(:,d));
  prop(d) = numel(uI{d})/siz(d);
end

prop(end) = size(nanI,1)/numel(mat);

end
