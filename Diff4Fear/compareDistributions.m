%% display distributions, means, & stddevs, before & after log transform

info_diff4fear;
r=5; ch=13;
baselinefile = 'S:\Teresa\Analyses\TempData\Diff4Fear\347\Baseline_347AD13_z15_fasterwavSpectrogram.mat';
      
%% load baseline freq file
      
disp(['Loading baseline freq data for rat #' ...
  num2str(ratT.ratnums(r)) ', ' allchs{ch}])
S = load(baselinefile,'freq');
BLfreq = S.freq;
S = [];

%% plot histograms of raw power for each frequency

bins = linspace(0, max(BLfreq.powspctrm(:))+1, 201);
N = NaN(numel(BLfreq.freq), numel(bins)-1);
rawmeans = mean(BLfreq.powspctrm, 3, 'omitnan');
rawstddevs = std(BLfreq.powspctrm, [], 3, 'omitnan');
freqs = repmat(BLfreq.freq,[1,1,size(BLfreq.powspctrm,3)]);

edges = 0;
for f = 1:numel(BLfreq.freq)
  edges(end+1) = mean([edges(end) BLfreq.freq(f)]);
end
edges(end+1) = inf;

figure(1); clf; subplot(2,1,1)
histogram2(freqs, BLfreq.powspctrm, edges, bins)

%% plot histograms of log power for each frequency

logpow = log(BLfreq.powspctrm);
logmeans = mean(logpow, 3, 'omitnan');
logstddevs = std(logpow, [], 3, 'omitnan');

subplot(2,1,2)
histogram2(freqs, logpow)

%% plot total histogram of raw power

figure(2); clf; subplot(2,1,1)
histogram(BLfreq.powspctrm);

%% plot total histogram of log power

subplot(2,1,2)
histogram(logpow);
