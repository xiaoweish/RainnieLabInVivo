function [ tdir ] = tserver()
%TSERVER Returns a string representing the address of Teresa's folder on
% the shared Rainnie Lab server, as appropriate to a Mac or PC

if ispc
    tdir = 'S:\Teresa\';
elseif ismac
    tdir = '/Volumes/yerkes2/DRLab/Teresa/';
else
  error('operating system not supported')
end

end

