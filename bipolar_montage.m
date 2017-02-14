function [ montage ] = bipolar_montage( sens, type )
% BIPOLAR_MONTAGE automatically generates bipolar montage structure from
%   sensor (e.g., electrode) position data
%   
% 	INPUTS:
%     sens = structure as described in ft_datatype_sens
%     type = string describing montage type, current options include:
%       'allNN' = all nearest neighbors, each pair of electrodes with the
%         minimum geometric distance apart, may be equivalent to one of the
%         following, depending on electrode spacing in each dimension
%       'AP' = anterior-posterior pairs, assuming similar ML & DV coords
%       'ML' = medial-lateral pairs, assuming similar AP & DV coords
%       'both' = both AP & ML pairs
%
%   OUTPUT:
%     montage = structure as described in ft_apply_montage
%
% by TEM 2/14/17

%% verify inputs

if nargin ~= 2
  error('both inputs are required')
end

sens = ft_datatype_sens(sens);

%% create outputs

montage.labelold = sens.label;

switch type
  case 'allNN'
    
  case 'AP'
    
  case 'ML'
    
  case 'both'

end

