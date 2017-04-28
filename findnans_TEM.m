function [uI, prop, nanI] = findnans_TEM(mat)
% FINDNANS_TEM finds the unique indices of all NaNs in a multidimensional matrix
%
%   Use as [uI, prop, nanI] = findnans_TEM(mat);
%
%   INPUT:  
%     mat   = a numeric matrix with any number of dimensions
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
nanI = cell(size(siz));  % one index per dim
uI = cell(size(nanI));
prop = zeros(numel(nanI)+1, 1);   % proportion of each dim & of whole array

[nanI{:}] = ind2sub(siz, find(isnan(mat(:))));  % deal indices into cells
nanI = [nanI{:}];   % concatenate cells into matrix

for d = 1:numel(uI)
  uI{d} = unique(nanI(:,d));
  prop(d) = numel(uI{d})/siz(d);
end

prop(end) = size(nanI,1)/numel(mat);
