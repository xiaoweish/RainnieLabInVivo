%% import Katie's fNIRS data from SAS
% doesn't work without SAS :(

sasfile = 'C:\Users\Teresa\Documents\Work\TECfNIRSpaper\fnirall13.sas7bdat';
xlsfile = 'C:\Users\Teresa\Documents\MATLAB\Add-Ons\Functions\Import data from SAS\code\sasread\SAS-Matlab Converter.xls';
[numeric,txt,raw] = sasread(sasfile,xlsfile);