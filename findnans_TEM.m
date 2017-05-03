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

if iscell(mat)
  if numel(mat) == 1
    mat = mat{1};
  else
    siz = cellfun(@size,mat, 'UniformOutput',false);
    if ~isequal(siz{:})
      error('cells can''t be concatenated if their sizes don''t match')
    end
    siz = siz{1};
    catdim = find(siz == 1,1,'first');
    if isempty(catdim)
      catdim = numel(siz) + 1;
    end
    mat = cat(catdim,mat{:});
  end
end

siz = size(mat);
nanI = cell(size(siz));         % one index per dim per NaN
uI = cell(size(siz));
prop = zeros(numel(siz)+1, 1); 	% proportion of each dim & of whole array

nanmat = isnan(mat);                        % whole logical array
[nanI{:}] = ind2sub(siz, find(nanmat(:)));  % deal indices into cells
nanI = [nanI{:}];                           % concatenate cells into matrix

if nargin < 2
  plt = false;
else
  plt = istrue(plt);
end

if plt
  figure; plotmatrix(nanI);
end

for d = 1:numel(uI)
  uI{d} = unique(nanI(:,d));
  prop(d) = numel(uI{d})/siz(d);
end

prop(end) = size(nanI,1)/numel(mat);

end
