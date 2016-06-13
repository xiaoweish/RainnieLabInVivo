function [sens,layout] = MWAlayout(cfg)
%MWALAYOUT Create Sensor Data and Layout for MicroWire Array Configurations
% Defines both 3D stereotaxic coordinates for each electrode (in the format
% of FT_DATATYPE_SENS) and a 2D approximation for plotting (created by
% FT_PREPARE_LAYOUT).
%
%   INPUTS
% cfg     = configuration structure describing N probes implanted in a
%           given rat, including the following fields:
%     cfg.atlascoord  = Nx3 array containing the target atlas coordinates
%                       (AP/ML/DV) of the most ventral electrode pair (or
%                       center) of each probe, with which bregma is
%                       measured.
%     cfg.angle       = Nx1 array containing the angles of approach, in
%                       degrees, for each probe. Positive angles mean the
%                       approach is from medial or posterior.
%     cfg.angledim    = Nx1 array containing 1 or 2 for each probe, 
%                       indicating that the angle is applied to the AP or
%                       ML dimension
%     cfg.elecspac    = Nx2 array of the spacing (in mm) between electrodes
%                       in the AP & ML dimensions, for each probe
%     cfg.label       = Nx1 cell array where the cell corresponding to each
%                       probe contains a cell array of strings representing
%                       the names of each channel, organized in the same
%                       way as the electrodes in the probe, assuming you're
%                       looking down at the rat's head from behind, as
%                       during surgery (i.e., rows are A -> P, columns are
%                       L -> R)
%     cfg.bregma      = Nx2 array containing the row & column values (.5 if
%                       between 2 electrodes) corresponding to the cell(s)
%                       in cfg.label that represent the longest electrode
%                       pair or probe center which targets cfg.atlascoord
%     cfg.shorter     = 0 if all wires within each probe are the same
%                       length, or an Nx1 cell array where the cell
%                       corresponding to each probe contains a numerical
%                       array of values representing how much shorter
%                       (negative if longer) each wire is compared to the
%                       longest one used for measuring bregma, these should
%                       be arranged in the same way as cfg.label
%
%   OUTPUTS
% sens    = FieldTrip structure that represents a sensor array, customized
%           for M intracranial electrodes, contains these fields:
%    sens.label     = Mx1 cell-array with channel labels
%    sens.elecpos   = Mx3 matrix with electrode positions
%    sens.chanpos   = identical to cfg.elecpos
%    sens.tra       = MxM matrix to equate electrodes and channels (array
%                     of 0s with 1s along the diagonal)
% layout  = FieldTrip structure required for plotting the topographical
%           distribution of the potential or field distribution, or for
%           plotting timecourses in a topographical arrangement, containing
%           the following fields:
%    layout.label   = Mx1 cell-array with channel labels
%    layout.pos     = Mx2 matrix with channel positions
%    layout.width   = Mx1 vector with the width of each box for
%                     multiplotting
%    layout.height  = Mx1 matrix with the height of each box for
%                     multiplotting
%    layout.mask    = optional cell-array with line segments that determine
%                     the area for topographic interpolation
%    layout.outline = optional cell-array with line segments that represent
%                     the head, nose, ears, sulci or other anatomical
%                     features

%% < FT_DATATYPE_SENS> (3D stereotaxic coordinates - atlas, not angled)

% Mx1 cell-array with channel labels
sens.label    = [label1(:); label2(:)];
% Nx3 matrix with electrode positions
sens.elecpos  = [];
% Mx3 matrix with channel positions (often the same as electrode positions)
sens.chanpos  = sens.elecpos;
% MxN matrix to combine electrodes into channels
sens.tra      = [];

sens = ft_datatype_sens(sens);
%% < FT_PREPARE_LAYOUT> (2D approximation for plotting)

end

