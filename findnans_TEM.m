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
nanI = cell(size(siz));   % one index per dim
uI = cell(size(nanI));
prop = zeros(numel(nanI)+1, 1);   % proportion of each dim & of whole array
nanmat = isnan(mat);   % whole logical array

if plt
  [llen,ldim] = max(siz);
  [slen,sdim] = min(siz);
  factor = ceil(llen/100);
  movingavg = movmean(nanmat,factor,ldim);
  expected = sum(movingavg,sdim)/slen; 
  switch ldim
    case 1
      plot(downsample(movingavg-expected,factor))
    case 2
      plot(downsample((movingavg-expected)',factor))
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
