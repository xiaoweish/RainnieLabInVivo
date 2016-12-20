%% load data and compare recording sources for quality & fidelity
% in vivo data is from stim electrode in GP
% in vitro data is from audio file played into beef

datafolder = 'S:\Teresa\Maysam\EnerCage\TestRecordings\';

%% recorded on Plexon rig, via Byunghun's adapter

Plexon{1} = load([datafolder 'Plexon-adapter\test recording.nex']);
Plexon{2} = load([datafolder 'Plexon-adapter\test recording1.nex']);

%% recorded via Byunghun's headstage powered inductively by EnerCage

EnerCage.invivo{1} = load([datafolder 'Byunghun_headstage\In_Vivo_Emory_12152016_ch14_wireless.mat']);
EnerCage.invitro{1} = load([datafolder 'Byunghun_headstage\In_vitro_test_wireless.mat']);

%% recorded via Byunghun's headstage powered by battery

Battery.invivo{1} = load([datafolder 'Byunghun_headstage\In_Vivo_Emory_12192016_ch14_battery1.mat']);
Battery.invivo{2} = load([datafolder 'Byunghun_headstage\In_Vivo_Emory_12192016_ch14_battery2.mat']);
Battery.invivo{3} = load([datafolder 'Byunghun_headstage\In_Vivo_Emory_12192016_ch14_battery3.mat']);
Battery.invitro{1} = load([datafolder 'Byunghun_headstage\In_vitro_test_DC.mat']);
