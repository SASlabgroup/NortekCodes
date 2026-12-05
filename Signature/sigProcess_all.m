% script to process raw Nortek Signature data, both burst and average cycles
% assuming an export from Signature software (not MIDAS)
% with coordinate rotations to ENU already included in the export
%
% Note that Burst and Average data usually are on different time steps
% but average data are included in burst mat files exported from Nortek Software
% (so run this in a directory with only burst expored files and everything will get processed)
%
% Note also that wave processing relies on UVZwaves.m function from SWIFT codes repo
%
% J. Thomson, Sep 2020
%       modibed from original AWAC processing (c. 2012)
%       using SWIFT codes for wave processing (https://github.com/SASlabgroup/SWIFT-codes)
%       and parts of Sam Brenner signature processing suite (2018)
%   Oct 2025: remove screening of backscatter for ice bins, 
%       keep ice histograms and wave spectra regardless of QC
%   Dec 2026: address offset in mean pressure and AST range
%        probably related to sound speed profile changes during CF "L2_4_SS" 2025-2026 deployment

clear all
tic

%% Site and file info
%site = 'S1A1'; lat = 70.48695; lon = -162.28278; doff=0.75; % CODA S1-A1, a sea spider 0.75 m off the seabed
%site = 'S2A1'; lat = 70.77422; lon = -149.47707; doff=0.75; % CODA S1-A1, a sea spider 0.75 m off the seabed
%site = 'S3A1'; lat = 70.39953; lon = -145.85623; doff=0.75; % CODA S1-A1, a sea spider 0.75 m off the seabed
%site = 'NORSE'; lat = 70.831946; lon = -6.399105; doff=385; % NORSE mooring, stablemoor
%site = 'STBMup'; lat = 48.56280 ; lon = -122.76700 ; doff=45; % Rosario mooring, stablemoor
%site = 'L1_2_SS'; lat = 70.85756519; lon = -150.6498465; doff=0.75; % a sea spider 0.75 m off the seabed
site = 'L2_4_SS'; lat = 71.00132872; lon = -150.0024359; doff=0.75; % a sea spider 0.75 m off the seabed
%site = 'L3_2_SS'; lat = 70.77345129; lon = -149.4765369; doff=0.75; % a sea spider 0.75 m off the seabed (SAME AS CODA S2-A1)

plotAST = false;  % option to plot AST raw data with pressure
plotspectra = false; % option to make a movie of all pressure and AST data, with related spectra

dataDir = ['./'];

fNameSigBase = ['S10*_SS_*.mat'];

flist = dir([dataDir fNameSigBase ]);
if length(flist) < 1, disp('*** no files, check fNameSigBase ***'), return, end

%% QC criteria

PresASToffset = 0;  % empirical (observed) offset between the pressure and the AST (should be zero, but -1.8 for L2_4_SS)

despike = true;  % option to despike raw AST (acoustic surface tracking) for waves and ice
trimvelocity = true;  % option to trim velocity profiles for ice draft... usually redundant to trim for surface reflections
rangefactor = 0.8; % applies when trimming velocity, set above 1.0 to be more tolerant, set 0.8 to be less tolerant
removeiceoutliers = false; % remove final ice products that are outliers

mindepth = 4; % minimum depth to process
mincorr = 20; % broadband Doppler correlation

minicethickness = -10; % min ice thickness considered valid during final screening, usually 0.2 (0.1 m is barometric noise)
maxicethickness = 30; % max ice thickness considered valid during final screening, usually 20
maxicespeed = 2; % limit on ice drift tracking esimate (m/s)
icebincenters = [0:.5:20]; % meters

maxwaveperiod = 20; % max wave period allowed during final screening, usually 20 s
minwaveperiod = 1; % min wave period allowed during final screening, usually 2 s
minwaveheight = 0.1; % smallest wave height observable, usually 0.2 m
minwaveheightfordir = 0.5; % smallest wave height for directional estimates, usually set to 1 m
maxtailshapeexponent = -2;  % max value for f^q in the tail (f> 0.3 Hz), theoretically -4, usually set to -3
maxicewithwaves = 0.5; % ice thickness beyond which all waves assumed spurious

%% initialize movie
if plotspectra,
    % initialize video
    vidObj = VideoWriter([site '_allspectra.avi'],'MPEG-4');
    open(vidObj);
end


%% Loop through files

bcounter = 1; % burst counter (across multiple files)
acounter = 1; % Avg counter (across multiple files)

for fi=1:length(flist)

    disp(['file ' num2str(fi) ' of ' num2str(length(flist))])
    load([dataDir flist(fi).name]) % this ble will have N bursts and M averages

    %% deal with MIDAS export by adding fieldnames compliant with Sig export
    if ~isfield(Data,'Burst_Time')
        disp('File from MIDAS, changing fieldnames to accomodate')
        Data.Burst_Time = Data.Burst_MatlabTimeStamp;
        Data.Burst_AltimeterDistanceAST = Data.Burst_AltimeterAST;
        Config.Burst_BlankingDistance = Config.burst_blankingDistance;
        Config.Burst_CellSize = Config.burst_cellSize;
        Config.Burst_NCells = Config.burst_nCells;
        Config.Burst_SamplingRate = Config.burst_sampleRate;
        Data.Burst_Temperature = Data.Burst_WaterTemperature;
        Config.Average_BlankingDistance = Config.avg_blankingDistance;
        Config.Average_CellSize = Config.avg_cellSize;
        Data.Average_NCells = Config.avg_nCells;
        Data.Average_Time = Data.Average_MatlabTimeStamp;
        Data.Average_Temperature = Data.Average_WaterTemperature;
        Config.Average_IceTrack = 'True'; %Config.avg_ice;
        Config.Average_Altimeter = 'True';
        Config.Average_AltimeterEnd = inf;
        Data.Average_AltimeterDistanceAST = Data.Average_AltimeterIceAST;
        Data = sigBeamMapping(Data,Config,'burst','enu');  % use Sam Brenner's code for ENU of the burst data (or assign NaN)
        %Data.Burst_VelEast = NaN(size(Data.Burst_VelBeam1));  % ENU are not part of MIDAS export!
        %Data.Burst_VelNorth = NaN(size(Data.Burst_VelBeam1));  % ENU are not part of MIDAS export!
    end


    %%%%%%%%%%%%%%%%%%%%%%%%%  BURST MODE DATA  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


    %% Loop through bursts (of that file) making wave and ice products

    % Find indices for each burst
    firstindex = find(Data.Burst_EnsembleCount==1);
    spacing = mean(diff(firstindex));
    if isnan(spacing), spacing=length(Data.Burst_EnsembleCount)-firstindex; end % exception for only one burst in file
    nb = length(firstindex);

    % Loop through bursts and process
    for b = 1:nb

        %% select burst data
        burstInd = firstindex(b) + [1:spacing] - 1;
        burstInd( burstInd > length(Data.Burst_Time) ) = [];
        ast = double( Data.Burst_AltimeterDistanceAST(burstInd) );
        pres = double( Data.Burst_Pressure(burstInd) );
        if plotAST, 
            figure(1), clf, 
            plot(ast), hold on, 
            plot(pres),
            set(gca,'YLim',[0 maxicethickness])
            drawnow, 
        end
        range = Config.Burst_BlankingDistance + Config.Burst_CellSize*[1:Config.Burst_NCells];
        velindex = find(range < min(ast),1,'last'); % bin of burst velocity profile to use in wave processing
        if isempty(velindex), velindex = 1; end
        if isfield(Data,'Burst_VelEast')
            u = double( Data.Burst_VelEast(burstInd, velindex ) );
            v = double( Data.Burst_VelNorth(burstInd, velindex ) );
        else
            u = NaN* double( Data.Burst_VelBeam1(burstInd, velindex ) );
            v = NaN* double( Data.Burst_VelBeam2(burstInd, velindex ) );
            disp('** No burst ENU transform, wave directios will be spurious')
        end
        bursttime = Data.Burst_Time(burstInd);
        rate = double( Config.Burst_SamplingRate );

        %% meta data
        sigBurst(bcounter).time = bursttime(1);
        sigBurst(bcounter).lat = lat;
        sigBurst(bcounter).lon = lon;
        sigBurst(bcounter).watertemp = mean( Data.Burst_Temperature(burstInd) );
        sigBurst(bcounter).depth = mean( Data.Burst_Pressure(burstInd) );
        medianast(bcounter) = median(ast);
        waterdepth = sigBurst(bcounter).depth + doff;


        %% QC for out of water
        if sigBurst(bcounter).depth < mindepth
            dryburst(bcounter)=true;
        else
            dryburst(bcounter)=false;
        end

        %% despike raw before wave and ice processing
        if despike
            ast = filloutliers(ast,'linear');
            u = filloutliers(u,'linear');
            v = filloutliers(v,'linear');
        end

        %% wave processing, assuming [u,v] are already rotated to [east, north]
        if length(burstInd) >= 0.9*Config.Burst_NSample
        [ Hpres, Tpres, Hig, Tig, Epres, fpres ] = Pwaves(pres, rate);
            sigBurst(bcounter).IGwaveheight = Hig;
            sigBurst(bcounter).IGwaveperiod = Tig;
            sigBurst(bcounter).presspectra.energy = Epres';
            sigBurst(bcounter).presspectra.freq = fpres';
        else
            sigBurst(bcounter).IGwaveheight = NaN;
            sigBurst(bcounter).IGwaveperiod = NaN;
            sigBurst(bcounter).presspectra.energy = NaN(size(Epres'));
            sigBurst(bcounter).presspectra.freq = NaN(size(fpres'));
        end
        
        [ Hs, Tp, Dp, E, f, a1, b1, a2, b2, check] = UVZwaves(u, v, ast, rate); % function from SWIFT codes repo
        
   if plotspectra
        figure(1), clf
        subplot(2,1,1)
        plot(ast), hold on, plot(pres)
        legend('ast [m]', 'pressure [db]'), xlabel('index []')
        title(datestr(bursttime(1)) )
        subplot(2,1,2)
        loglog(f,E)
        axis([1e-3 1 1e-6 1e1])
        ylabel('Energy density [m^2/Hz]')
        xlabel('Frequency [Hz]')
        currFrame = getframe(gcf);
        writeVideo(vidObj,currFrame);
    end

        if ~isnan(E)
            bt = polyfit(log(f(f>0.3)),log(E(f>0.3)),1);
            tailshape = bt(1);
        else
            tailshape = inf;
        end
        if tailshape <= maxtailshapeexponent & Hs > minwaveheight & Tp > minwaveperiod & Tp < maxwaveperiod,
            sigBurst(bcounter).sigwaveheight = Hs;
            sigBurst(bcounter).peakwaveperiod = Tp;
            sigBurst(bcounter).peakwavedirT = Dp;

        else
            sigBurst(bcounter).sigwaveheight = NaN;
            sigBurst(bcounter).peakwaveperiod = NaN;
            sigBurst(bcounter).peakwavedirT = NaN;
        end
        sigBurst(bcounter).wavespectra.energy = E';
        sigBurst(bcounter).wavespectra.freq = f';
        sigBurst(bcounter).wavespectra.a1 = a1';
        sigBurst(bcounter).wavespectra.b1 = b1';
        sigBurst(bcounter).wavespectra.a2 = a2';
        sigBurst(bcounter).wavespectra.b2 = b2';
        sigBurst(bcounter).wavespectra.check = check';

        %% ice stats
        draft = sigBurst(bcounter).depth - median(ast) - PresASToffset;
        if draft > minicethickness & draft < maxicethickness
            sigBurst(bcounter).icethickness = draft;
            sigBurst(bcounter).icehistogram.Nobs = hist( sigBurst(bcounter).depth - ast , icebincenters);
            sigBurst(bcounter).icehistogram.bincenters = icebincenters;
        else
            sigBurst(bcounter).icethickness = NaN;
            sigBurst(bcounter).icehistogram.Nobs = NaN(size(icebincenters));
            sigBurst(bcounter).icehistogram.bincenters = NaN(size(icebincenters));
        end

        %% increment overall burst counter (keeps counting across files)
        bcounter = bcounter+1;

    end % close burst loop for that file


    %%%%%%%%%%%%%%%%%%%%%% AVERAGE MODE DATA %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


    %% loop through Avgd ensembles (of that file) making profiles and ice

    %% QC data to close to surface (or out of water) and with low correlations

    z = double( doff + Config.Average_BlankingDistance + Config.Average_CellSize .* [1: Data.Average_NCells(1)] );
    beamangle = 25;
    %    maxrange = double(Data.Average_AltimeterPressure) * cosd(beamangle); % times series of max range
    maxrange = double(Data.Average_Pressure) * cosd(beamangle); % times series of max range
    trimcells = ones(size(maxrange))*(z-doff) > rangefactor*maxrange*ones(size(z))  | Data.Average_CorBeam1 < mincorr | ...
        Data.Average_CorBeam2 < mincorr | Data.Average_CorBeam3 < mincorr | Data.Average_CorBeam4 < mincorr;
    Data.Average_VelEast(trimcells) = NaN;
    Data.Average_VelNorth(trimcells) = NaN;
    Data.Average_VelUp1(trimcells) = NaN;
    Data.Average_VelUp2(trimcells) = NaN;
    %Data.Average_AmpBeam1(trimcells) = NaN;
    %Data.Average_AmpBeam2(trimcells) = NaN;
    %Data.Average_AmpBeam3(trimcells) = NaN;
    %Data.Average_AmpBeam4(trimcells) = NaN;

    % Find indices for each ensemble
    firstindex = find(Data.Average_EnsembleCount==1);
    spacing = mean(diff(firstindex));
    na = length(firstindex);

    for a=1:na

        AvgInd = firstindex(a) + [1:spacing] - 1;
        AvgInd( AvgInd > length(Data.Average_Time) ) = [];

        if ~isnan(AvgInd)

            %% meta data
            sigAverage(acounter).time = Data.Average_Time(AvgInd(1));
            sigAverage(acounter).lat = lat;
            sigAverage(acounter).lon = lon;
            sigAverage(acounter).watertemp = median(Data.Average_Temperature(AvgInd));
            sigAverage(acounter).depth = median(Data.Average_Pressure(AvgInd));

            %% QC for out of water
            if sigAverage(acounter).depth < mindepth
                badavg(acounter)=true;
            else
                badavg(acounter)=false;
            end

            %% avg profiles
            sigAverage(acounter).z = z;
            if size(Data.Average_VelEast,1) == 1 % check if ENU needs to be reshaped (as in NORSE, but not CODA)
                checklength = length(Data.Average_Time) * length(z) - size(Data.Average_VelEast,2);
                if checklength ~=0
                    Data.Average_VelEast(end + [1:checklength]) = NaN;
                    Data.Average_VelNorth(end + [1:checklength]) = NaN;
                    Data.Average_VelUp1(end + [1:checklength]) = NaN;
                    Data.Average_VelUp2(end + [1:checklength]) = NaN;
                end
                Data.Average_VelEast = reshape(Data.Average_VelEast, length(Data.Average_Time), length(z));
                Data.Average_VelNorth = reshape(Data.Average_VelNorth, length(Data.Average_Time), length(z));
                Data.Average_VelUp1 = reshape(Data.Average_VelUp1, length(Data.Average_Time), length(z));
                Data.Average_VelUp2 = reshape(Data.Average_VelUp2, length(Data.Average_Time), length(z));
            end
            sigAverage(acounter).east = nanmean( Data.Average_VelEast(AvgInd,:) );
            sigAverage(acounter).north = nanmean( Data.Average_VelNorth(AvgInd,:) );
            sigAverage(acounter).up = ( nanmean(Data.Average_VelUp1(AvgInd,:)) + nanmean(Data.Average_VelUp2(AvgInd,:)) ) ./ 2;
            sigAverage(acounter).backscatter1 = nanmean( Data.Average_AmpBeam1(AvgInd,:) );
            sigAverage(acounter).backscatter2 = nanmean( Data.Average_AmpBeam2(AvgInd,:) );
            sigAverage(acounter).backscatter3 = nanmean( Data.Average_AmpBeam3(AvgInd,:) );
            sigAverage(acounter).backscatter4 = nanmean( Data.Average_AmpBeam4(AvgInd,:) );

            %% avg ice products (if tracking enabled)
            sigAverage(acounter).icethickness = NaN;

            if Config.Average_IceTrack(1:4) == 'True' & Config.Average_Altimeter(1:4) == 'True' & ...
                    Config.Average_AltimeterEnd > sigAverage(acounter).depth
                ast = Data.Average_AltimeterDistanceAST(AvgInd)';
                if despike
                    ast = filloutliers(ast,'linear');
                end
                distance = mean(ast);
                %distance = mean( [Data.AverageIce_DistanceBeam1(AvgInd)' Data.AverageIce_DistanceBeam2(AvgInd)' ...
                %Data.AverageIce_DistanceBeam3(AvgInd)' Data.AverageIce_DistanceBeam4(AvgInd)' ]); % if no altimeter
                draft = sigAverage(acounter).depth - distance - PresASToffset;
                if draft>minicethickness & draft<maxicethickness & isfield(Data,'AverageIce_VelSpeed')
                    sigAverage(acounter).icethickness = draft;
                    sigAverage(acounter).icespeed = mean( Data.AverageIce_VelSpeed(AvgInd) );
                    sigAverage(acounter).icedir = mean( Data.AverageIce_VelDirection(AvgInd) );
                    sigAverage(acounter).icehistogram.Nobs = hist( sigAverage(acounter).depth - ast, icebincenters);
                    sigAverage(acounter).icehistogram.bincenters = icebincenters;
                elseif draft>minicethickness & draft<maxicethickness & ~isfield(Data,'AverageIce_VelSpeed')
                    sigAverage(acounter).icethickness = draft;
                    sigAverage(acounter).icespeed = NaN;
                    sigAverage(acounter).icedir = NaN;
                    sigAverage(acounter).icehistogram.Nobs = hist( sigAverage(acounter).depth - ast, icebincenters);
                    sigAverage(acounter).icehistogram.bincenters = icebincenters;
                else
                    sigAverage(acounter).icethickness = NaN;
                    sigAverage(acounter).icespeed = NaN;
                    sigAverage(acounter).icedir = NaN;
                    sigAverage(acounter).icehistogram.Nobs = NaN(size(icebincenters));
                    sigAverage(acounter).icehistogram.bincenters = NaN(size(icebincenters));
                end
            else
            end


            %% increment the overall average counter
            acounter = acounter+1;

        else
        end

    end % close Avgd loop


end % close file loop

if plotspectra
    close(vidObj);
end

%%%%%%%%%%%%%%%%%%%%%%%%   CLEAN UP  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% apply burst QC
sigBurst(dryburst) = [];
medianast(dryburst) = [];

%% bad avg QC
for si=1:length(sigAverage)
    if length(sigAverage(si).east) < length(sigAverage(si).z)
        badavg(si) = true;
    end
end
sigAverage(badavg) = [];


%% remove peak direction if spread too large or waves too small (SNR problem)

for si=1:length(sigBurst)
    [m fpindex] = min( abs( sigBurst(si).peakwaveperiod - sigBurst(si).wavespectra.freq ) );
    a1 = sigBurst(si).wavespectra.a1(fpindex);
    b1 = sigBurst(si).wavespectra.b1(fpindex);
    a2 = sigBurst(si).wavespectra.a2(fpindex);
    b2 = sigBurst(si).wavespectra.b2(fpindex);
    dir1(si) = atan2(b1,a1) ;  % [rad], 4 quadrant
    dir2(si) = atan2(b2,a2)/2 ; % [rad], only 2 quadrant
    spread1(si) = sqrt( 2 * ( 1 - sqrt(a1.^2 + b1.^2) ) );
    spread2(si) = sqrt( abs( 0.5 - 0.5 .* ( a2.*cos(2.*dir2(si)) + b2.*cos(2.*dir2(si)) )  ));
    if 180/3.14*spread1(si) > 85 | sigBurst(si).sigwaveheight < minwaveheightfordir | isnan( sigBurst(si).sigwaveheight )
        sigBurst(si).peakwavedirT=NaN;
    end
end

%% remove waves if average ast and pressure do not match

badwaves = find( [sigBurst.icethickness] > maxicewithwaves); 
for bi = badwaves
    sigBurst(bi).sigwaveheight = NaN;
    sigBurst(bi).peakwaveperiod = NaN;
    sigBurst(bi).peakwavedirT = NaN;
end

%% remove ice speeds that are unrealistically fast

badicespeed = find( [sigAverage.icespeed] > maxicespeed );
for bi = badicespeed
    sigAverage(bi).icespeed = NaN;
    sigAverage(bi).icedir = NaN;
end


%% remove ice thickness outliers (but keep all ice histograms)

windowlength = 100; 

if removeiceoutliers
    badBurstice = find(isoutlier([sigBurst.icethickness],'movmean',windowlength));
    for bi = badBurstice
        sigBurst(bi).icethickness = NaN;
    end

    badAverageice = find(isoutlier([sigAverage.icethickness],'movmean',windowlength));
    for bi = badAverageice
        sigAverage(bi).icethickness = NaN;
        sigAverage(bi).icespeed = NaN;
        sigAverage(bi).icedir = NaN;
    end

end

%% trim velocity profiles for ice... recalc the surface reflection limits

if trimvelocity

    for sa = 1:length(sigAverage)
        effectivedepth = (sigAverage(sa).depth - sigAverage(sa).icethickness);
        effectiverange = effectivedepth * cosd(beamangle); 
        icecells = find( (z - doff ) + Config.Average_CellSize  > rangefactor*effectiverange );
        sigAverage(sa).east( icecells  ) = NaN;
        sigAverage(sa).north( icecells  ) = NaN;
        sigAverage(sa).up( icecells  ) = NaN;
        %sigAverage(sa).backscatter1( icecells  ) = NaN;
        %sigAverage(sa).backscatter2( icecells  ) = NaN;
        %sigAverage(sa).backscatter3( icecells  ) = NaN;
        %sigAverage(sa).backscatter4( icecells  ) = NaN;
    end

end

%% sort results
[time sortinds] = sort([sigBurst.time]);
sigBurst = sigBurst(sortinds);

[time sortinds] = sort([sigAverage.time]);
sigAverage = sigAverage(sortinds);

%% save output

save( [site '_Signature_all_processed.mat'], 'sigBurst','sigAverage','site');

toc

%% summary plot

panels = 6;
chunks = find(diff([sigAverage.time])>1/24); % indices of contiguous data chunks (for pcolors)
nc = length(chunks) + 1; % number of chunks
chunks = [0 chunks length([sigAverage.time])];

figure(100), clf

ax(1) = subplot(panels,1,1); % wave heights
plot([sigBurst.time],[sigBurst.sigwaveheight],'b*')
datetick
set(gca,'YLim',[0 1.1*max([sigBurst.sigwaveheight])])
cb = colorbar; set(cb,'Visible','off')
ylabel('H_s [m]')
title(site,'interp','none')

ax(2) = subplot(panels,1,2); % ice draft
plot([sigBurst.time],[sigBurst.icethickness],'b-',[sigAverage.time],[sigAverage.icethickness],'g--')
datetick
set(gca,'YLim',[0 15])
cb = colorbar; set(cb,'Visible','off')
ylabel('Ice [m]')
legend('burst','average')


ax(3) = subplot(panels,1,3); % temperature
plot([sigBurst.time],[sigBurst.watertemp],'b-',[sigAverage.time],[sigAverage.watertemp],'m--')
datetick
%set(gca,'YLim',[-2 15])
cb = colorbar; set(cb,'Visible','off')
ylabel('Temperature [C]')

for ci = 1:nc
    thisc = [ (chunks(ci)+1) : chunks(ci+1) ];
    if length(thisc) > 1 

    if ci==1, ax(4) = subplot(panels,1,4); else axes(ax(4)), end % east profiles
    pcolor([sigAverage(thisc).time], sigAverage(thisc(1)).z,reshape([sigAverage(thisc).east],...
        length(sigAverage(thisc(1)).z),length([sigAverage(thisc).time])))
    hold on
    plot([sigAverage(thisc).time],[sigAverage(thisc).depth],'k-')
    plot([sigAverage(thisc).time],[sigAverage(thisc).depth]-[sigAverage(thisc).icethickness],'g-')
    set(gca,'YLim',[0 1.1*max([sigAverage.depth])+1])
    shading flat
    datetick
    ylabel(['z [m]'])
    caxis([-.5 .5])
    colormap(gca,nawhimar);
    cb = colorbar; cb.Label.String = 'East [m/s]';

    if ci==1, ax(5) = subplot(panels,1,5); else axes(ax(5)), end % north profiles
    pcolor([sigAverage(thisc).time], sigAverage(thisc(1)).z,reshape([sigAverage(thisc).north],...
        length(sigAverage(thisc(1)).z),length([sigAverage(thisc).time])))
    hold on
    plot([sigAverage(thisc).time],[sigAverage(thisc).depth],'k-')
    plot([sigAverage(thisc).time],[sigAverage(thisc).depth]-[sigAverage(thisc).icethickness],'g-')
    set(gca,'YLim',[0 1.1*max([sigAverage.depth])+1])
    shading flat
    datetick
    ylabel(['z [m]'])
    caxis([-.5 .5])
    colormap(gca,nawhimar);
    cb = colorbar; cb.Label.String = 'North [m/s]';

    if ci==1, ax(6) = subplot(panels,1,6); else axes(ax(6)), end % backscatter profiles
    pcolor([sigAverage(thisc).time], sigAverage(thisc(1)).z,reshape([sigAverage(thisc).backscatter1],...
        length(sigAverage(thisc(1)).z),length([sigAverage(thisc).time])))
    hold on
    plot([sigAverage(thisc).time],[sigAverage(thisc).depth],'k-')
    plot([sigAverage(thisc).time],[sigAverage(thisc).depth]-[sigAverage(thisc).icethickness],'g-')
    set(gca,'YLim',[0 1.1*max([sigAverage.depth])+1])
    shading flat
    datetick
    ylabel(['z [m]'])
    %colormap(gca,bone);
    cb = colorbar; cb.Label.String = 'Backscatter [dB]';

    end

end

linkaxes(ax,'x')

print('-dpng',[site '_Signature_all_processed.png'])
savefig([site '_Signature_all_processed.fig'])

%% ice plot

figure(101), clf
colormap gray
cmap = colormap;
cmap = flipud(cmap);
colormap(cmap)

clear N
d = sigBurst(1).icehistogram.bincenters;
for si=1:length(sigBurst)
    N(si,:) = sigBurst(si).icehistogram.Nobs;
end

iceax(1) = subplot(3,1,1);
if any(~isnan(d))
    pcolor([sigBurst.time],d,N'), hold on, shading flat
    %plot([sigBurst.time],[sigBurst.icethickness],'bo')
    datetick
    ylabel('ice thickness [m]')
    title('Burst mode')
    cb=colorbar;
    cb.Label.String = 'N observations';
else
end

clear N
d = sigAverage(1).icehistogram.bincenters;
for si=1:length(sigAverage)
    N(si,:) = sigAverage(si).icehistogram.Nobs;
end

iceax(2) = subplot(3,1,2);
if any(~isnan(d))
    pcolor([sigAverage.time],d,N'), hold on , shading flat
    %plot([sigAverage.time],[sigAverage.icethickness],'g.')
    datetick
    ylabel('ice thickness [m]')
    title('Avg mode')
    cb=colorbar;
    cb.Label.String = 'N observations';
else
end

iceax(3) = subplot(3,1,3);
%quiver([sigAverage.time],0,[sigAverage.icespeed].*sind([sigAverage.icedir]), [sigAverage.icespeed].*cosd([sigAverage.icedir]))
plot([sigAverage.time],[sigAverage.icespeed],'.')
datetick
ylabel('ice drift [m/s]')
title('Avg mode')
cb=colorbar;
cb.Visible = 'off';

linkaxes(iceax,'x');

print('-dpng',[site '_Signature_ice.png'])
savefig([site '_Signature_ice.fig'])

%% use plotSWIFT (from SWIFTcodes repo) to plot more wave details
plotSWIFT(sigBurst)
figure(1), print('-dpng',[site '_wavestats.png'])
figure(3), caxis([-3 1]), print('-dpng',[site '_wavespectra.png'])


