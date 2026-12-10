function [out,out1]=d_rail(varargin)

% d_rail: meshing utilities for rail applications
%
% <a href="matlab:d_rail('nmap')">List configurations (nmap)</a>
% <a href="matlab:d_rail('MeshDb')">Mesh database</a>
% <a href="matlab:d_rail('tuto')">Tutorial</a> <a href="matlab:sdtweb('_taglist','d_rail')">TagList</a>

%  Etienne Balmes, Guillaume Vermot des Roches
% Copyright SDTools & SNCF I&R, 2019-2025

%#ok<*ASGLU,*NASGU,*NOSEM,*NBRAK>
obj=[];evt=[];
if nargin==0; help d_rail
    return; 
else; [CAM,Cam]=comstr(varargin{1},1);carg=2;
end

if comstr(Cam,'script');[CAM,Cam]=comstr(CAM,7);
%% 

if comstr(Cam,'dv1')
%% #TutoDvbeam: d_rail('ScriptDv1'); 

%% Step init : initialize interface
% keywords{var{projM,osM},fcn{}}
dyn_ui('SetWD','@tempdir/TutoBallast'); % change the working directory if necessary
ofact('mklserv_utils -silent');
PA=dyn_ui('paramvh');projM=PA.nmap;osM=dyn_ui('paramosM');
projM('dyn_solve.eig')=struct('EigOpt',[5 200 -1e3],'freq','@ll{10,3000,1000}');

%% Step meshDvRailSleeper  : simple meshing example
% keywords{var{PA.ms>var.ms,PA.mt>var.mt,SliceCfg,TrackCfg},fcn{dyn_mesh.Slice,dyn_solve.RangeLoop}}
% d_rail('tutoDvBeam -s{init,mesh}')
sdtu.logger.status('CmdDisp','on'); % Turn logViewer on

% Define Slice parameters
RA=d_dynavoie('nmap.Map:SliceMesh.Rail+Sleeper'); % xxxgm2eb miss Convert in SliceCfg doc
RA.value(end+1,1:2)={'Reduce',struct('RedType','Modal{fmax3000}','Rayleigh',[0 1e-6])};
SliceCfg=RA;SliceCfg.value(2,:)=[];% no convert here
projM('S1')=SliceCfg;
      
% Define track Parameters and place sensors
TrackCfg=struct('type','GenTrack','nb_slices',15,'Sens',{{'s1(4:12):Std:Rail:z'}});
TrackCfg.Link={'dyn_solve(''eig 5 150 -1e3'')','Compute/display track modes'
               'dyn_post(''ViewSlice{cf10}'')','Compute/display slice modes'};
projM('T1')=TrackCfg;
projM('CurExp')={'SliceCfg{S1}';'TrackCfg{T1}'};%;'RunCfg{feplot}'}; % save current experiment
Range=dyn_solve('Range',projM('CurExp'));
RT=struct('nmap',projM);sdtm.range(RT,Range);

%dyn_solve('RangeLoop -reset -save1',Range); 
%dyn_solve('RangeLoop -save0',Range); 

PA.ms % current slice, see sdtweb var.ms

if sdtweb('_TutoNeed','figgen')
 % xxxeb2gm : PA.ms and PA.mt commonly used in dynavoie
 cf=feplot(2,';');feplot(PA.ms);fecom showfipro
 comgui('imwrite',2,'@tempdir/sdtdemos/plots/d_rail_TutoDvbeam_Slice.png')
 cf=feplot(2,';');feplot(PA.mt);fecom showfipro
 comgui('imwrite',2,'@tempdir/sdtdemos/plots/d_rail_TutoDvbeam_Track.png')
 % sdtweb tutoDvBeam xxx prepare documentation pages
end

%% step disp : analyze dispersion diagram 
% keywords{var{},fcn{fe_homo.DftDisp,tutoDvBeam.d_rail.tutoDvBeam.disp}}

PA=dyn_ui('paramvh');projM=PA.nmap;
if ~isfield(PA,'ms')||isempty(PA.ms); d_rail('tutoDvBeam -s{init,mesh}');end

RO=struct('Range',struct('ncx',1./linspace(.05,.49,50)), ...
    'fmax',3e3,'ModalFilter',20, ...
    'EigOpt',[2 40 -1e5],'projM',projM,'UseLong',1);
projM('fe_homo.dftDisp')=RO; % store option
RD=struct('mno',(0:10)','cf',102,'ci',112,'ktype','kc','unit','SI', ...
    'cios',{{'@line',{'marker','.','linestyle','none'}}},...
    'cfos',{{'d.',{'FiCevalZ'},'p.',{'ImToFigN','WrW49c'}}},'fmax',3e3);
projM('fe_homo.dftInitSelDef')=RD;
fe_homo('dftDisp',stack_get(PA.mt,'','s1','g'),RO);fe_homo('dfpInitSelDef',struct('projM',projM))


if sdtweb('_TutoNeed','figgen')
 comgui('imwrite',112,'@tempdir/sdtdemos/plots/d_rail_TutoDvbeam_DispF.png')
end

% s1=sdth.urn('s1',PA.mt);cdm.spy(s1)
% dyn_post('PostRecept'); % calculate transfer at sensors and plot
% sdtweb _bp fe_coor lrik

%% Step Modal : analyze frequency response
% keywords{var{ms,mt},fcn{dyn_solve.Eig,tutoDvBeam.d_rail.tutoDvBeam.modal}}

T30=TrackCfg;T30.nb_slices=30;T30.slice0s=9; T30.Sens={'S+.*:z'};
dyn_solve('RangeLoop',struct('TrackCfg',{{'T1',T30}})); 
PA.nmap('dyn_solve.eig')=struct('EigOpt',[5 400 -1000], ...
'freq','@ll{10,3000,1000}','cf',2,'ci',3,'name','Fz>Az{f,pos,io}','time',{{'a'}}, ...
 'po',2);
dyn_solve('eig')

if sdtweb('_TutoNeed','figgen')
 % xxx prepare documentation pages
 
 fe_homo('viewNodeLines ci3 YFcn"@(Y)(1./max(abs(Y),[],2)).*real(Y)" scale semilogx')
 comgui('imwrite',3,'@tempdir/sdtdemos/plots/d_rail_TutoDvbeam_zz_fpos.png')
 iicom('ch4');
 comgui('imwrite',3,'@tempdir/sdtdemos/plots/d_rail_TutoDvbeam_yy_fpos.png')

 % analyze evolution of transfers
 ci=iiplot;C1=ci.Stack{'Fz>Az'};x=C1.X{2}
 iicom('ch',{'Pos',find(ismember(round(x*100),[0:4]'*60));'IO',1})
 c4=sdth.urn('iiplot(3).clone'); iicom(c4,'curveinit',C1);
 %fe_homo('viewNodeLines ci4 YFcn"@(Y)phaseb(Y,1)-phaseb(Y(:,145),1)" scale semilogx ')
 fe_homo('viewNodeLines ci4 YFcn"@(Y)phaseb(Y,1)" scale semilogx ')
 cingui('objset',c4,{'@OsDic',{'CbR{string,phase}'}})

 fe_homo('ShowcbTR')

end


%% Step Impact : Transient impact
% Define the simulation to be done on the track model

if size(PA.mt.Elt,1)~=320
    d_rail('tutoDvBeam -s{init,mesh}')
    T30=TrackCfg;T30.nb_slices=30;T30.slice0s=6; T30.Sens={'S+.*:z'};
    dyn_solve('RangeLoop',struct('TrackCfg',{{'T1',T30}})); 
end
% sdtweb dyn_solve time
SimuCfg={'Impact',struct('xload',4,'weight',10e-3);... % 10 kg at x=7.2m
         'Time',struct('tf',.01,'dt',1e-4,'sig','cnimpact:CosHan{1,1k,5}')
         'dyn_post(PostSpaceTime)',struct('ci',3,'name','1kHz')}; % impact simulation
R2=struct('SimuCfg',{{'S1',SimuCfg}}); % format the range
%sdtweb _bp fe_time iternewton % clear SkipMkl%SkipMkl=1;
dyn_solve('RangeLoop -reset -save0',R2); % build the model and store in the interface
% verify vg close to 1600 m/s 
% vg=ginput(2);vg=diff(vg);vg=vg(1)/vg(2)

% same at lower frequencies
SimuCfg={'Impact',struct('xload',4,'weight',10e-3);... % 10 kg at x=7.2m
         'Time',struct('tf',.2,'dt',1e-4,'sig','cnimpact:CosHan{1,100,5}')
         'dyn_post(PostSpaceTime)',struct('ci',3,'name','100Hz')}; % impact simulation
R2=struct('SimuCfg',{{'S1',SimuCfg}}); % format the range
dyn_solve('RangeLoop -reset -save0',R2); % build the model and store in the interface
% verify vg close to 288 m/s 

% dyn_post('PostRailDef')
c3=iiplot(3,';');dyn_post('PostSpaceTime');c3.ua.YFcn='r3=log10(abs(r3));';
c3.ua.YFcn='r3=real(r3)/max(r3(:));';iiplot(c3);iicom(';ylin;');clim([-.01 .01]);ylim([0 .02])


%% Step TrackWheel : model with track and wheel
l1={'Vehicle',struct('VehType','UIC60_Sections.mat#Wheel','v0',80, ...
    'x0','$x_start-2','xf','$x_start-1')}; 
dyn_solve('RangeLoop',struct('SimuCfg',{{'S1',l1}}));
PA=dyn_ui('paramvh');

mo1=PA.mt;mo1=fesuper('fsemodel-join2',mo1);feplot(mo1);fecom('showfipro')

%% Step transient : moving vehicle
% d_rail('TutoDvBeam-s{init,mesh}')

l1={'Vehicle',struct('VehType','Axle','v0',80,'x0','$x_start-2','xf','$x_start-1');... % define vehicle speed
   'Time',struct('NeedV',1,'NeedA',1,'dt',1e-4)}; % time integration par.
Range=struct('SimuCfg',{{'S1',l1}});
dyn_solve('RangeLoop',Range);

dyn_post('ViewRestAll -light'); % display deformation animation


%% Step meshJoint  : mesh section and joint
% d_rail('TutoDvBeam-s{init,mesh}')
% keywords{var{ms,mt},fcn{dyn_solve.Eig,t_dynavoie.meshslice}}

projM('S2')=sprintf('railu(%s)',rail19('nmap.Trk21ref.Ref21'));
% projM('S2')='railu(UIC60{}:sleeperM450PI:padSN)' 
% projM('S2')='railu(U60{padSN,sleeperM450PI}:ec41)'
projM('CurExp')={'SliceCfg{S2}'}; % save current experiment
%
Range=dyn_solve('Range',projM('CurExp'));
RT=struct('nmap',projM);sdtm.range(RT,Range);

% 
% % Define Slice parameters
% RA=d_dynavoie('nmap.Map:SliceMesh.Rail+Sleeper'); % xxxgm2eb miss Convert in SliceCfg doc
% RA.value(end+1,1:2)={'Reduce',struct('RedType','Modal{fmax3000}','Rayleigh',[0 1e-6])};
% SliceCfg=RA;SliceCfg.value(2,:)=[];% no convert here
% projM('S1')=SliceCfg;
% 
% % Define track Parameters and place sensors
% TrackCfg=struct('type','GenTrack','nb_slices',15,'Sens',{{'s1(4:12):Std:Rail:z'}});
% TrackCfg.Link={'dyn_solve(''eig 5 150 -1e3'')','Compute/display track modes'
%                'dyn_post(''ViewSlice{cf10}'')','Compute/display slice modes'};
% projM('T1')=TrackCfg;


%% Step Admin : end step for tutorial administration

if sdtweb('_TutoNeed','figgen')
 %% d_visco('TutoCompPly -s{admin} -reset ')
 d_rail('heveaCpFig')
end
%% EndTuto

elseif comstr(Cam,'jic')
%% #TutoJIC: Isolating rail joint example

%% Step init : initialize interface
% keywords{var{projM,osM},fcn{}}
dyn_ui('SetWD','@tempdir/TutoJIC'); % change the working directory if necessary
ofact('mklserv_utils -silent');
PA=dyn_ui('paramvh');projM=PA.nmap;osM=dyn_ui('paramosM');RT=struct('nmap',projM); 
projM('dyn_solve.eig')=struct('EigOpt',[5 200 -1e3],'freq','@ll{10,3000,1000}');
ci=iiplot(2);cf=feplot(3);
%sdtm.urnCb(RT.nmap,'Map:Cb.viewSensTop');

%% step MeshSlice : generate generic slice s1 and joint slice meshes
% possibly run step uic60view for coarse mesh 

% define joint (actually 6 sleepers)
RM=cingui('paramedit -DoClean2','prero.railu.MeshSlice', ...
    {struct('half',0,'RailX',-1500:50:1500, ...
    'SlX',[-1200 -630 -150 150 630 1200]/1000, ... % cumsum([150 480 570])
    'RailName','UIC60_Sections.mat#UIC60_U91ra+e','SleeperName','COSTU31NAG', ...
    'PadType','SN','repMat','{Pad<Pad20}','store','joint', ...
    'SMass',600,'k_ballast',2e8,'Or_tr',[0 759.4 0.2]/1000),[]});
RT.nmap('railu.MeshSlice')=struct('CurSlice',RM,'cf',3,'os',{{'@fecom','view2'}});
railu.MeshSlice(RT);projM=RT.nmap; %
% define standard sleeper
RM2=cingui('paramedit -DoClean2','prero.railu.MeshSlice',{struct('half',0,'RailX',-300:50:300, ...
    'SlX',0,'RailName','UIC60_Sections.mat#UIC60_U91ra','SleeperName','COSTU31NAG', ...
    'PadType',RM.PadType,'repMat',RM.repMat,'store','s1', ...
    'SMass',RM.SMass,'k_ballast',2e8,'Or_tr',[0 759.4 0.2]/1000),[]});
RT.nmap('railu.MeshSlice')=struct('CurSlice',RM2,'cf',3,'os',{{'@fecom','view2'}});
railu.MeshSlice(RT);s10=RT.nmap('s1');%
if 1==2
  PA.ms=s10;dyn_solve('Eig{SEms,peig2,EigOpt5 20 -1e6}');c20=feplot(20);c20.sel='egid-1';
  PA.ms=s10;dyn_solve('Eig{SEms,peig50,EigOpt5 20 -1e6}');c20=feplot(20);c20.sel='egid-1';
  % ms=s1;d1=fe_eig(ms,[5 100 1e3]);feplot(ms,d1)
end

%% step RedShort : reduce a short track with both section types

f1=sdtu.f.safe('@tempdir/TutoJIC/MtRedShort_UIC60_U91.mat');
% JicReset=1; d_rail('TutoJIC-s{init,MeshSlice,RedShort};');% force reset
% d_rail('TutoJIC-s{DispS1};')
if exist(f1,'file')&&~evalin('base','exist(''JicReset'',''var'')');
 load(f1,'mt');%cf=feplot(3,';');fecom('load',f1)
elseif 1==1
 %% This reduction phase is long 
 if ~exist('RM2','var');d_rail('TutoJIC-s{init,MeshSlice};');end
 % preMeshTrack
 RM3=struct('cf',3,'cfos',{{'@fecom', ...
    ';colorfacew-alpha0-edgealpha.1;view2;showbas{deflen,.1}'}});
 RM3.preTrack={'slNum','SE'
    1:5,'s1';6,'joint';7:10,'s1'};
 RM3.slNum0=6;% Position the sleeper origin

 RM3.Do={'GenTrack','presens','reduce'};
 DoOpt=sdtm.pcin('prero.railu.MeshTrack');
 RT.nmap('railu.MeshTrack')=cingui('paramedit -DoClean2',DoOpt,RM3);
 % preRed
 RR=struct('preRed',{{'SE','Red' 
    's1',struct('RedType','Modal{fmax3000,EigOpt5 40 -1e6,peig2,static-1})')
    'joint',struct('RedType','Modal{fmax3000,EigOpt 5 40 -1e6,peig 5,static-1})', ...
      'Tl','s1.Tr','Tr','s1.Tl','CoorFmax',2e5) 
    }},'store',f1);
 RT.nmap('dyn_solve.reduce')=RR;
 mt=railu.MeshTrack(RT);cf=feplot(3,';'); % GenTrack,PreSens,Reduce
 sdtu.logger.link('s','d_rail(''TutoJIC-s{DispS1};'')','DispS1');
end
if evalin('base','exist(''JicReset'',''var'')')
 PA.mt=fe_case(mt,'stack_rm','SensDof'); dyn_solve('eig')
end

% DebugRedP2=1  sdtweb fe_homo order_terms_with_kept_energy 
%{
%Fastening_IG90220.pdf Nabla approximation de la raideur latérale  cisaillement 
 S=1e-2*8e-2;h=4e-3;G=2e9/2/1.3;G*S/h
% approximation vis (très raide)
 A=1e-2^2*pi;G=210e9/2/1.3;L=3e-3; 5/6*G*A/L
% Stage Hassan  Cisaillement semelle
 S=.19*.12;h=9e-3; G=14e6/2/1.49; G*S/h
%}


%% step RedS1 Only  -2
if sdtweb('_TutoNeed','s1')
    %d_rail('tutoJIC -s{Init,RedS1} -need{s1}')
    RM2=cingui('paramedit -DoClean2','prero.railu.MeshSlice',{struct('half',0,'RailX',-300:50:300, ...
        'SlX',0,'RailName','UIC60_Sections.mat#UIC60_U91ra','SleeperName','COSTU31NAG', ...
        'PadType','SN','store','s1', ...
        'repMat','{Pad<Pad8}','k_ballast',2e8,'Or_tr',[0 759.4 0.2]/1000),[]});
    RT.nmap('railu.MeshSlice')=struct('CurSlice',RM2,'cf',3,'os',{{'@fecom','view2'}});
    railu.MeshSlice(RT);s10=RT.nmap('s1');%
% Pad<PadOrtho
    f2=sdtu.f.safe('@tempdir/TutoJIC/MtRedShortS1_UIC60_U91.mat');
    RM3=struct('cf',3,'cfos',{{'@fecom', ...
        ';colorfacew-alpha0-edgealpha.1;view2;showbas{deflen,.1}'}});
    RM3.preTrack={'slNum','SE';1:2,'s1'};
    RM3.slNum0=1;% Position the sleeper origin

    RM3.Do={'GenTrack','presens','reduce'};
    DoOpt=sdtm.pcin('prero.railu.MeshTrack');
    RT.nmap('railu.MeshTrack')=cingui('paramedit -DoClean2',DoOpt,RM3);
    % preRed
    RR=struct('preRed',{{'SE','Red'
     's1',struct('RedType','Modal{fmax3000,EigOpt5 40 -1e6,peig2,static-1})','CoorFmax',2e5)
     }},'store',f2);
    RT.nmap('dyn_solve.reduce')=RR;
    mt=railu.MeshTrack(RT);cf=feplot(3,';'); % GenTrack,PreSens,Reduce

end


%% step preTest : assemble pretest configuration

% scp elan:/o/balmes/scratch/TutoJIC/MtRedPre_UIC60_U91.mat /cygdrive/d/scratch/TutoJIC/.
f3=sdtu.f.safe('@tempdir/TutoJIC/MtRedPre_UIC60_U91.mat');
% JicReset=1; d_rail('TutoJIC-s{init,MeshSlice,RedShort};');% force reset
% JicReset=1; d_rail('TutoJIC-s{preTest,FreqResp};');% force reset
if exist(f3,'file')&&~evalin('base','exist(''JicReset'',''var'')')
    load(f3,'mt')
    s1a=stack_get(mt,'','s1','g');joa=stack_get(mt,'','joint','g');
else
 %  d_rail('TutoJIC-s{init,MeshSlice,RedShort,PreTest};');
 if ~exist('RM3','var');d_rail('TutoJIC-s{init,MeshSlice,RedShort};');end
 off=10;
 RM4=struct('cf',3,'cfos',{{'@fecom', ...
    ';colorfacew-alpha0-edgealpha.1;view2;showbas{deflen,.1}'}});
 RM4.preTrack={'slNum','SE'
    1:off-1,'s1';off,'joint';off+(1:39),'s1'};RM4.slNum0=off;
 li=gae24('ExpSensor');  RM4.preSens=li(:,[2 1]); % Define sensors 
 RM4.Do={'GenTrack','reduce','presens',sprintf('store{"%s"}',f3)};
 DoOpt=sdtm.pcin('prero.railu.MeshTrack');
 RT.nmap('railu.MeshTrack')=cingui('paramedit -DoClean2',DoOpt,RM4);
 mt=railu.MeshTrack(RT);

end
% disp(cbM)
% load(f1)

%% step freqResp : solve frequency response and analyze

if 1==2
 s1=s1a; i1=fe_c(s1.DOF,feutil('findnode proid201',s1),'ind');s1.K{4}(i1,i1)=s1.K{4}(i1,i1)*5;
 j1=joa; i1=fe_c(j1.DOF,feutil('findnode proid201',j1),'ind');j1.K{4}(i1,i1)=j1.K{4}(i1,i1)*5;
 mt=stack_set(mt,'SE','s1',s1);mt=stack_set(mt,'SE','joint',j1);
end

% d_rail('TutoJIC-s{init,PreTest};')
PA=dyn_ui('paramvh');projM=PA.nmap;%osM=dyn_ui('paramosM');
NM=1200;
projM('dyn_solve.eig')=struct('EigOpt',[5 NM -1e4],'freq','@ll{50,3000,1000}', ...
    'Out','HamAcc','In','vz52','cf',3,'name','Fz>Az{f,pos,io}','time',{{'u'}}, ...
    'Loss',0,'ci',2); % Loss2 cpx

PA.mt=mt; dyn_solve('eig')

ci=iiplot(2,';');%ci.Stack{'COH'}=[];i1=strncmpi(ci.Stack(:,2),'Fz>',3);ci.Stack{i1,2}='Test';
gae24('expsf{modulus,ci13,"chW+32:z",,xlim100 1500}')
gae24('expsf{nline,ci14,"chW+32:z",xlim80 1500}');
gae24('viewW32_recep')% W32_Recep > 
%iimouse('view',gca,[ 0.5 0.5 9.16 0.5 0.5 0.5 0.00 1.00 0.00 6.61]);

figure(1);semilogy(cf.def.data(:,1),'+');axis tight;ii_plp((size(cf.def.data,1)-52)*[1 0]);grid on
viewDef=fe2ss('@viewDef');
ci=iiplot; viewDef(ci.ga,struct('CurrentPoint',[300 0 0])); % nearest mode


ci.Stack{end}.ID=struct('po',RT.nmap('Learns1').data([2 3 7:10 13 15:18 20:end],1)*[1 0]);iiplot

c22=feplot(22);feplot(c22,s10);c22.def=RT.nmap('Learns1');c22.sel={'egid-1','showficevalz'};


% eval(cbM('viewNodeLineR'))

%s1=fe_case(mt,'Sens','In');d1=struct('def',s1.cta','DOF',s1.DOF,'lab',{s1.lab});
%s1=fe_case(mt,'Sens','Out');d2=struct('def',s1.cta','DOF',s1.DOF,'lab',{s1.lab});

%% step SleeperResp : solve frequency response and analyze
d_rail('TutoJIC-s{init,PreTest};')
projM('dyn_solve.eig')=struct('EigOpt',[5 800 -1e4],'freq','@ll{50,3000,1000}', ...
    'Out','HamAcc','In','s2a','cf',2,'name','Fz>Az{f,pos,io}','time',{{'u'}}, ...
    'Loss',2,'ci',3);
PA.mt=mt; dyn_solve('eig')


%% step Impact : compute impact responses 

%xxx 

%% step UIC60View : generate coarse view 
if 1==2 
    f1=d_rail('wd','UIC60_Sections.mat');load(f1{1},'sections')
   mo1=sections('UIC60_U91ra+e');mo1.Elt=feutil('removeelt egid-1',mo1);
   elt=feutil('objectbeamline',[ ... 
    1 5 394 514 360 144 161 719 1235 1252 ...
    1037 882 1036 1394 1395 1 ],[301 301]);
   elt(1,1:8)=[Inf abs('line2') 0 -1]; mo1=feutil('addelt',mo1,elt);
   elt=feutil('objectbeamline',[  24 40 0 1372 1356],[310 310]);
   elt(1,1:8)=[Inf abs('line2') 0 -1]; mo1=feutil('addelt',mo1,elt);
   sections('UIC60_U91ra+e')=mo1;

  mo1=sections('UIC60_U91ra');mo1.Elt=feutil('removeelt egid-1',mo1);
   elt=feutil('objectbeamline',[ ... 
    1 5 394 514 360 144 161 719 1235 1252 ...
    1037 882 1036 1394 1395 1 ],[301 301]);
   elt(1,1:8)=[Inf abs('line2') 0 -1]; mo1=feutil('addelt',mo1,elt);
   sections('UIC60_U91ra')=mo1;
  sdtm.store(f1{1},'sections')
end

%% step dispS1

 %d1=stack_get(s1,'','Learn','g');c22=feplot(22,';');feplot(c22,s10,fe_def('subdef',d1,d1.data(:,2)==2));
 
 if 1==1 % First check selection of wave groups
  PA.mt=mt; 
  %   'H.Bending',12+(1:8),[1 0 0];'V.Bending',37:44,[0 .8 0];'Torsion',[25:28 33:36],[0 0 1]}}, ...
  %'Group',{{'Name','Indices','color';'H.Bending',1:4,[1 0 0];'V.Bending',5:8,[0 .8 0];'Torsion',9:12,[0 0 1]}}, ...
  % with added mass 
  PA.nmap('mFilt')={'Name','Indices','color';'BendY',[9 10 12 13],[1 0 0];'Torsion',[18 19 22 23],[0 0 1];'BendZ',[1:3 6 7 25 26 27 30 31],[0 .8 0]};
  dyn_solve('eig{peig2,cf21,SEs1}');
 end
 s1=stack_get(PA.mt.Stack,'','s1','g');%PA.ms=s1;
 RO=struct('Range',struct('ncx',1./linspace(.05,.49,100)),'fmax',3e3,'EigOpt',[2 80 0],'projM',projM,'UseLong',1);
 projM('fe_homo.dftDisp')=RO; % store option
 RD=struct('mno',(0:10)','cf',102,'ci',112,'ktype','kc','unit','SI', ...
    'cios',{{'@line',{'marker','.','linestyle','none'}}},...
    'cfos',{{'d.',{'FiCevalZ'},'p.',{'ImToFigN','WrW49c'}}},'fmax',3e3,'sel','egid-1');
 projM('fe_homo.dftInitSelDef')=RD;
 fe_homo('dftDisp',s1,RO);fe_homo('dfpInitSelDef',struct('projM',projM)); xlim([0 1500]);
 % comgui('imwrite',112,'R26_S1_Disp.png')
 % comgui('imwrite',112,'R26_S1_DispPad8.png')

if 1==2 % Display modes of superelements
  PA=dyn_ui('paramvh'); PA.mt=mt;PA.nmap('dyn_solve.eig')=struct('EigOpt',[5 100 -1e5]);
  dyn_solve('eigSEs1 -cf21'); dyn_solve('eigSEjoint -cf20')
  n1=[sortrows(feutil('getnode proid399',s1),5);sortrows(feutil('getnode proid398',s1),5)];
  n1=reshape(n1(:,1),[],2);cg=get(102,'userdata');

  d1=projM('CurDftDef');
  fe_c(d1.DOF,n1(:,1)+.03)*d1.def

end




%% EndTuto

elseif comstr(Cam,'dv2')
%% #TutoDvSpringMass: beam mass model d_rail('ScriptDv2'); 

%% step disp : analyze dispersion diagram 
% keywords{var{},fcn{fe_homo.DftDisp}}
%mo1=d_mesh('beamtrack{ncell 1,lc .05,cyc}');
%mo1=d_rail('meshbeamMass{half0,cyc,lc.1}');
PA=dyn_ui('paramvh');projM=PA.nmap;

Range=struct('ncx',sdtm.urnValUG('@ll(2.01,20,40)'));
RO=struct('Range',Range,'fmax',3e3,'ModalFilter',20, ...
    'EigOpt',[2 40 -1e5],'projM',projM,'UseLong',1);
projM('fe_homo.dftDisp')=RO; % store option
RD=struct('mno',(0:10)','cf',102,'ci',112,'ktype','kc','unit','SI', ...
    'cios',{{'@line',{'marker','.','linestyle','none'}}},...
    'cfos',{{'d.',{'FiCevalZ'},'p.',{'ImToFigN','WrW49c'}}},'fmax',3e3);
projM('fe_homo.dftInitSelDef')=RD;

RB=struct('projM',projM);
mo1=d_rail('meshbeamMass{half0,cyc,lc.1}',RB);projM('CurModel')=mo1;
projM('CurExp')={'RunCfg{fe_homo(dftDisp),fe_homo(dfpInitSelDef)}'};
sdtm.range(struct('nmap',projM))

% railu.MeshSlice('{rail60-E1,M450,SN,SubSpring}')
% xxx gaetan profiles 
if 1==2
 RS=struct( ...
  'SubType','Spring', ...
  'SleeperType','Monoblock', ...
  'RailType','beam', ...
  'RailName','UIC60');
 list={'Slice',RS};
 r1=struct('ToolTip','Ballast only track without symmetry and custom rails', ...
    'value',{list});
 r2('RailBeam')=r1;
end

%% step dfrf : forced response
mo1=stack_set(mo1,'info','Freq',sdtm.urnValUG('@ll{1,3k,500}')');
mo1=fe_case(mo1,'DofLoad','In',struct('def',eye(2),'DOF',[1.03;1.02]));
PreSens={'tlab','RailL:vz','RailR:vz','SleeperL:vz'
         'SensId',1.03,5.03,4.03}';
mo1=fe_case(mo1,'SensDofInFEM','Out',PreSens);
mo1=stack_set(mo1,'info','EigOpt',[2 30]);projM('CurModel')=mo1;


RD=struct('Range',Range,'fmax',3e3,'ModalFilter',30,'FRF',1,'projM',projM,'UseLong',1);
% cingui('paramedit -doclean2','prero.fe_homo.dftDisp',{RD,''})
projM('fe_homo.dftDisp')=RD; % store option
sdtm.range(struct('nmap',projM))

[d2,h2,perResp]=fe_homo('dftDisp-frf',mo1,RD);
RD=struct('mno',(0:10)','cf',102,'ci',112,'ViewHist',h2,'ktype','kc','fmax',3e3);
fe_homo('dfpInitSelDef',mo1,d2,RD);fecom('ShowFiCEvalz')

RV=struct('hist',h2,'ktype','kc','doGetData',1);
RV.sens=fe_case(mo1,'sens');
RV.ci=2;RV.PlotInfo='2D-type"surface"';
RV.os={'@axes',{'colormap',ii_plp('colormapband',parula(5))}, ...
       '@OsDic',{'cbTR{string,log(vel)}'}};
C2=fe_homo('DfpViewCurve',perResp,RV); % Build curve model for q(omega,k)

%% step dvTimeImpact : time impact using dynavoie
% sdtu.grep('-R -i','formalGeo','@dynavoie\m\*.m')
% sdtu.grep('-R -i','impact','@dynavoie\tex\*.tex')

PreExp={'MeshCfg{railu(BeamMass{half0,lc.1}),{rep{nb_slices15},prrline}}'};
RT=struct('nmap',vhandle.nmap);RT.nmap('CurExp')=PreExp;
RT.nmap('Vehicle')=struct('Type','MovingLoad','x0',5,'xf',5,'v0',0);
RT.nmap('Impact')='Impact{xload 4.2,weigth10m,tlen.1}';
RT.nmap('SimuCfg')='SimuCfg{2,1e-4,sigCosHan}';
sdtm.range(RT);mt=RT.nmap('CurModel');%d2=mo2.nmap('CurTime');
% mt=dyn_mesh('vehicleadd MovingLoad',mt,)

RT.nmap('CurExp')={'MeshCfg{railu(CurModel),{Impact}}';'SimuCfg';'RunCfg{time,feplot}'};
sdtm.range(RT);

PA=dyn_ui('paramvh');PA.mt=mt;
l1={'Impact',struct('xload',4.2,'weight',10e-3,'tlen',.1);... % impact at x=7.2m
    'Time',struct('tf',2,'dt',1e-4)}; % 2s simu
Range=struct('TrackCfg',{{'T1',mt}},... % give previous model as entry
             'SimuCfg',{{'S1',l1}}); 
dyn_solve('RangeLoop',Range); % compute
dyn_post('PostRecept'); % display receptance of the track
dyn_post('ViewRestAll'); % display deformation animation



if 1==2
 l1={'Vehicle',struct('VehType','Axle','v0',80,'x0','$x_start-2','xf','$x_start-1');... % define vehicle speed
   'Time',struct('NeedV',1,'NeedA',1,'dt',1e-4)}; % time integration par.
 Range=struct('SimuCfg',{{'S1',l1}});
 dyn_solve('RangeLoop',Range);
 dyn_post('ViewRestAll -light'); % display deformation animation
end



%% EndTuto

else;
        sdtweb('_link','sdtweb(''t_exp19'',''ref'')');
end

elseif comstr(Cam,'solve');[CAM,Cam]=comstr(CAM,6);


elseif comstr(Cam,'load');[CAM,Cam]=comstr(CAM,5);
%% #Load 

if comstr(Cam,'jic')
 %% #LoadJIC : isolating joint experiment

S1a=10*ones(1,12); S1a(2)=15; % 125 strikes

RO.li={'Name','ToolTip','meta'
  'S1a','coarse 12 point sleeper S+1', ...
    struct('wd','27_05/*T1*','In','s1a','Out','HamAcc','rep',S1a)
 'S2a','coarse 12 point sleeper S+2', ... 
  struct('wd','27_05/*_T2*','In','s2a','Out','HamAcc','rep',6*ones(1,12))
 'S1b','sleeper S+1', ...
  struct('wd','28_05/*_S1','In','s1b','Out','HamAcc', ...
  'rep',[6*ones(1,9) 5 6*ones(1,6) 5 6 6 6])
 'S2b','sleeper S+2', ...
  struct('wd','28_05/*_S2','In','s2b','Out','HamAcc','rep', ...
   [6*ones(1,17) 5 6 6 6 6 6 6 6 6 6 6 7 6 6 6 6 6 6 6]) % xxxgae one or 2 missing strike
 'S32b','sleeper S+32', ...
  struct('wd','28_05/*_S32','In','s32b','Out','HamAcc','rep',6*ones(1,2*10)) % xxxgae one missing strike
 'Attaches','line of attaches', ...
  struct('wd','28_05/*_Attaches','In','sX','Out','HamAcc')
 'vZHF','metal vertical', ...
  struct('wd','28_05/*metal*vertical','In','vZ52','Out','HamAcc','rep',[5*ones(1,10) 4 5*ones(1,41)])
 'vYHF','metal lateral', ...
  struct('wd','28_05/*metal*lateral','In','vY52','Out','HamAcc','rep',[5*ones(1,52)])
 'vZMF','plastique vertical', ...
  struct('wd','28_05/*_plast*vertical','In','vZ13','Out','HamAcc','rep',[5*ones(1,12) 10])
 'vYMF','plastique lateral', ...
  struct('wd','28_05/*_plast*lateral','In','vY13','Out','HamAcc','rep',5*ones(1,13))
 'vZLF','masse vertical', ...
  struct('wd','28_05/*_Masse*vertical','In','vZ52','Out','HamAcc','rep',5*ones(1,52))
 'trainA','train passages accel', ...
  struct('wd','*acc*/2026*/','In','','Out','TrainAcc','PreMeta','pas*\Passage_train.csv')
 'trainM','train passages mic', ...
  struct('wd','*mic*/2026*/','In','','Out','TrainMic','PreMeta','pas*\Passage_train.csv')
 };
if strcmpi(Cam,'jicback'); out=RO;return;end
 r3=gae24('ExpSensor'); 
 RO.preLab=r3{strcmp(r3(:,2),'HamAcc')}.tdof(:,[2 1]);
 RO.preLab2=r3{strcmp(r3(:,2),'TrainAcc')}.tdof(:,[2 1]);

RO.wda=sdtu.f.firstdir({'D:\sdtdata\rail19\mat\26_EssaiVoie', ...
    sdtu.f.safe('@OneDrive/*/SN*/e*/26_e*'),'/o/sdtdata/rail19/mat/26_EssaiVoie'});
if carg<=nargin
 %% possibly specific 
 tag=varargin{carg};carg=carg+1;
 li=RO.li(strcmpi(RO.li(:,1),regexprep(tag,{'_freq','\.mat'},{'',''})),:);
 if size(li,1)==1;li{1}=tag;end
end

c2=comgui('guiiiplot;',2); osM=sdtroot('paramOsM',c2);
projM=sdth.urn('iiplot(2).nmap');

for jpar=1:size(li,1)
 %% loop on files 
 if strcmpi(li{jpar,1},'name');continue;end
 RC=li{jpar,3};RC.name=li{jpar,1};
 [RC.wd,RC.wdsrc]=fileparts(RC.wd);
 wd=sdtu.f.safe(struct('FileName',fullfile(RO.wda,RC.wd,RC.wdsrc),'dir',1,'safe',1));
 if isempty(wd); wd=sdtu.f.safe(fullfile(RO.wda,RC.wdsrc));end
 FileName=fullfile(fileparts(wd),[RC.name '.mat']);
 flog=fullfile(wd,['./Read' RC.name '.txt']);

f2=fullfile(RO.wda,[RC.name '.mat']); if exist(f2,'file');FileName=f2;end
if isKey(projM,'mt');mt=projM('mt');
elseif evalin('base','exist(''mt'',''var'')')
  mt=evalin('base','mt');projM('mt')=mt;
else
 load(fullfile(RO.wda,'wires.mat'),'mt');
 projM('mt')=mt;
 eval(iigui({'mt'},'SetInBaseC'))
end
if ~isfield(RC,'In');RC.In=RC.name;end
if isfield(RC,'Out')&&~isempty(RC.Out)
 wire=sdth.urn(RC.Out,mt);if ~isempty(wire);wire.name=RC.Out; RC.Out=wire; end
end
if ~isempty(RC.In)
 wire=sdth.urn(RC.In,mt); if ~isempty(wire);wire.name=RC.In; RC.In=wire; end
end

if contains(Cam,'reset')&&isempty(wd)
    fprintf('Missing %s\n',sdtm.toString(RC));
elseif ~isempty(c2.Stack{['Pre' RC.name]}) 
 %% #LoadJIC.Reuse PreName 
 Time=c2.Stack{['Pre' RC.name]};
 [i2,i3]=ismember(Time.X{2}(:,1),RO.preLab2(:,1));
 Time.X{2}(i2,1)=RO.preLab(i3(i2),2);c2.Stack{['Pre' RC.name]}=Time;

 Time=feval(process_r('@SigEvt'),Time);
 ta=Time.Source.Range;
 i3=find((ta(:,'istop')-ta(:,'istart'))*Time.X{1}(2)<5);
 Time(:,:,i3)=[]; % Too short if below 5 s

 i3=ta(:,'jTrain');i4=find(sparse(i3,1,1)>1);
 M=[];mis={};
 if isempty(i3)
 end

 for j4=1:max(i3)
  if isempty(M)
   f1=sdtu.f.safe('@onedrive/*\SNCF_IR*\exchange\26_Es*\pas*\Passage_train.csv');
   M = readtable(f1);
  end
  i5=find(i3==j4);
  t=abs(ta(i5,'Time')-datenum(M{j4,'DateObservation'}))/(1/24/60);
  %i6=sdtm.indNearest()
  %i5=i5(>3); % above 3mn skip
  if any(t<3)
    i5(sdtm.indNearest(t,0))=[];
  end
  if ~isempty(i5); mis{end+1}=i5;end
 end
 Time(:,:,vertcat(mis{:}))=[]; % remove repeated jTrains or above 3mn
 f3='trainAvel'; 
 if  ~isKey(projM,f3)
   load(fullfile(RO.wda,'trainAvel.mat'),'Range');
   ta.param=sdth.sfield('addselected',ta.param,Range.param,{'vel','vend','FileName'});
   ta=Time.Source.Range;
   i4=~ismember(Range.ColumnName,{'Time','WSet','istart','istop','toff','wd'});
   if strncmpi(Time.Source.name,'trainA',6)
    Time(:,:,~ismember(ta.table(:,1),Range.table(:,1)))=[]; % Keep selected
    i3=~ismember(Range.table(:,1),ta.table(:,1));
    Range.table(i3,:)=[];Range.param.vel.data(i3)=[];
    ta.ColumnName=Range.ColumnName;
    ta.table(:,i4)=Range.table(:,i4);
    elseif any(strcmpi(Time.Source.name,{'s2a','s2b','s1a','s1b','s32b'}))
        return;
    else % xxx RangeMerge
    coef=24*360;i3=~(ismember(round(ta.table(:,1)*coef),round(Range.table(:,1)*coef)));
    Time(:,:,i3)=[]; % remove those with different times
    i3=~ismember(Range.table(:,1),ta.table(:,1));
    Range.table(i3,:)=[];Range.param.vel.data(i3)=[];
    [~,i3]=ismember(Range.table(:,1),ta.table(:,1));
    ta.table(i3,i4)=Range.table(:,i4);ta.ColumnName(1,i4)=Range.ColumnName(1,i4);
    if size(Time.Source.X{2},1)==3
        r2=vhandle.nmap({'Ame 1 Y','W-4:y';'Micro 1','M0:p';'Micro 2','M24:p'});
        Time.Source.X{2}(:,1)=cellfun(@(x)r2(x),Time.Source.X{2}(:,1),'uni',0);
    end
   end
   %C3=load(sdtu.f.safe('@onedrive/*\SNCF_IR*\exchange\26_Es*\trainAvel.mat'));
 end

 iicom(c2,'curveinit','Time',Time);
 iicom('showd_rail.JicTimeA')

elseif ~iscell(FileName)&&exist(FileName,'file')&&~contains(Cam,'reset')
 %% actually load
 if nargin==1; continue; end % Do not load full list (init phase)
  r1=sdtm.load(FileName);

  RO.preGroup={'(P1|P2)','P32','S\d'};
  if isfield(r1,'Time')&&strncmpi(r1.Time,'vz',2)
   wire=load(fullfile(RO.wda,'wires.mat'),'In51');r1.wire=wire.In51;
  elseif isfield(r1,'Test')&&strncmpi(r1.Test.name,'vz',2)
   wire=fe_case(projM('mt'),'getdata','HamAcc');
   st1=cellfun(@(x)x.lab,wire.Stack(:,3),'UniformOutput',false);
  end
  %st=regexprep(r1.Test.X{2}(:,1),{'P([\d]*)a','P([\d]*)p','S([\d]*)'},{'W+$1','F+$1','S+$1'})

 st2=intersect(fieldnames(r1),{'Time','Test','COH'});
 for j2=1:length(st2)
  %% rename specific labels using preLab with naming convention change
  X=r1.(st2{j2}).X{2}(:,1);if any(strncmpi(X,'Piste',5));RO.preLab=RO.preLab2;end
  [i1,i2]=ismember(lower(X),lower(RO.preLab(:,1)));
  if all(i2);r1.(st2{j2}).X{2}(:,1)=RO.preLab(i2,2);end % safe tlab
  if any(strcmpi(X,'marteau'))
    st3={'W+1:y' 'Ame 1 Y';'W+1:z' 'Ame 1 Z';'W+2:y' 'Ame 2 Y';'W+2:z' 'Ame 2 Z';'F+2:y' 'Patin 1 Y';'F+2:z' 'Patin 1 Z';'W+32:y' 'Ame 3 Y';'W+32:z' 'Ame 3 Z';'F+32:y' 'Patin 2 Y';'F+32:z' 'Patin 2 Z';
          'S+0i:z' 'Traverse 1 Z';'S+1i:z' 'Traverse 2 Z';'S+1c:z' 'Traverse 3 Z';'S+1e:z' 'Traverse 4 Z';'S+2i:z' 'Traverse 5 Z';'S+2c:z' 'Traverse 6 Z';'S+2e:z' 'Traverse 7 Z';'S+3i:z' 'Traverse 8 Z';
          'hammer','Marteau'};
    [i1,i2]=ismember(X,st3(:,2));X=st3(i2);
  else;
   X=regexprep(X,{'P([\d]*)a','P([\d]*)p','S(?:\+)([\d]*)'},{'W+$1','F+$1','S+$1'});
  end
  r1.(st2{j2}).X{2}(:,1)=X;
  r1.(st2{j2}).X{2}(:,2)=regexprep(r1.(st2{j2}).X{2}(:,2),'m/s$','m/s2');
 end
 if ~isfield(r1,'Time')
 else
 %% uniform time as a SigEvt
 Time=r1.Time;RO.ns=size(Time.Y,2);
 %if ~isfield(Time,'Range'); error('Should be SigEvt');end
 % if length(Time.X)~=2&&size(Time.Y,2)*size(Time.Y,3)==size(r1.Time.info,1)
 %  Time.info(:,5)={size(Time.X{1},1)};
 %  Time.Y=reshape(permute(Time.Y,[1 3 2]),[],size(Time.Y,2));
 %  r1.Time=[];Time.X(3)=[];Time.Xlab(3)=[]; Time.meta.Fs=1/diff(Time.X{1}(1:2));
 % end
 if length(Time.X)==2
     eval(iigui({'Time'},'SetInBaseC')) 
     %Time=r1.Time;

     if ~isfield(Time,'Range')
         error('Remove')
         ua=struct('ColumnName',{{'Time','vel','WSet','istart','istop','toff','wd'}}, ...
         'table',[rem(datenum(Time.info(1:RO.ns:end,3)),1)*24]*[1 0 0  0 0], ...
         'name',Time.name,'setSort',sdtm.enum('uisetSort','filter sort') );
      i1=vertcat(Time.info{:,5});i1=i1(1:size(Time.Y,2):end,end);
      colM=sdtu.ivec('ColList',ua.ColumnName);ua.param.colM=colM;
      ua.table(:,colM('toff'))=cell2mat(Time.info(1:RO.ns:end,4));
      Ntrig=size(Time.info,1)/size(Time.Y,2); 
      if diff(Time.X{1}(1:2))>=1e4; 
         Time.X{1}=Time.X{1}/diff(Time.X{1}(1:2))^2; warning('fixed dt reading error');
      end
      ua.table(:,colM('istart'))=cumsum([1;i1(1:end-1)])';
      ua.table(:,colM('istop'))=cumsum(i1)';
      ta=vhandle.tab(ua);
      Time.Range=ta;Time=rmfield(Time,'info');
     end
     ta=Time.Range; t=ta.table(:,1);
     if max(t)<24
         ta.table(:,1)=ta.table(:,1)+1; % File time is 1hour earlier (first train 5.29)
         ta.param.Time=struct('LabFcn', ...
             'sprintf(''(%s)'',datestr(val/24,''HH-MM-SS''))', ...
             'ShortFmt',1);
     else
         ta.param.Time=struct('LabFcn', ...
             'sprintf(''(%s)'',datestr(val,''dd-mm HH-MM-SS''))', ...
             'ShortFmt',1);
         ta.param.FileName={'@Time'};
     end
     ta.param.jTrain=struct('LabFcn','sprintf(''%i'',val)','ShortFmt',1);
     if any(strcmpi(ta.ColumnName,'TrainType'))
         ta.param.TrainType.ShortFmt=1;
         ta.param.FileName={'@jTrain','@Time','@TrainType'};
     end
     if ~isa(Time,'curvemodel')
      Time.Range=ta; 
      if ~isfield(Time.meta,'fs'); 
          Time.meta.fs=diff(Time.X{1}([1 end]))/(size(Time.X{1},1)-1);
      end
      Time.X{1}=[0 1/Time.meta.fs]';
      stack_set(c2,'info',['Pre' Time.name],Time);
      Time=feval(process_r('@SigEvt'),Time);
     end 
     eval(iigui({'Time'},'SetInBaseC')) 
 end
 if Time.Source.X{1}(2)>1e3;Time.Source.X{1}=[0;1./Time.Source.X{1}(2)];end
 if isfield(RC.In,'tdof')
      %% #checkImpacts using .rep field -2
      if ~isfield(RC,'rep');error('Need rep field');end
       eval(iigui({'Time','RC'},'SetInBaseC')) 
       if ~isa(Time,'curvemodel');Time=feval(process_r('@SigEvt'),Time);end
       repBlock=gae24('@repBlock');Time=repBlock(Time,RC);
       gae24('expCoh',Time,RC); % _freq.mat generation
 end

 end

 eval(iigui({'c2','osM','RC'},'SetInBaseC'))
 if isfield(RC,'In')&&isfield(RC.In,'Node');
    wire=RC.In;
    if isfinite(wire.Elt(1));wire.Elt=feutil('addelt','quad4',wire.Elt);end
    cf=feplot(wire); cf.sel='-Test';
    if ~isempty(RC.Out);fe_case(cf.mdl,'SensDof','Out',RC.Out);end
 end
 if isfield(r1,'Test')
    iicom(c2,'curveinit','Test',r1.Test);
    c2.Stack{'curve','COH'}=r1.COH;
 elseif ~isfield(r1,'Test')
     stack_set(c2,'curve','Time',Time);
     d_rail('loadjic',Time.name) % Reprocess for speeds
 end
  return


elseif iscell(wd)&&~isscalar(wd)
 %% #LoadJICtrain read train passages -2
 wd=sdtu.f.safe(fullfile(RO.wda,fileparts(RC.wd)));
 if iscell(wd);cd(wd{1});else; cd(wd);end
 if iscell(flog)
  [a,flog]=fileparts(flog{1});flog=fullfile(fileparts(a),[flog '.txt']);
 end
 if exist(flog,'file');delete(flog);end;diary(flog);
 imctermite=ufread('@imctermite'); % actually read 
 if contains(RC.wd,'mic');RC.oType='evtseq';else; RC.oType='rep';end
 Time=imctermite('./2026*/D*01*/*.raw',RC);
 Time.meta.ToolTip=li{jpar,2}; 

 eval(iigui({'Time','RC'},'SetInBaseC'))
 sdtm.store(['../' RC.name '.mat'],'Time')
 diary('off');sdtu.logger.link('open',flog)
 if strcmpi(RC.oType,'evtseq');return;end


else
 %% #ExpTloadRaw : load raw to .mat  t_gae24('exptload','s1b') -3
 wd0=pwd;cd(wd)
 if exist(flog,'file');delete(flog);end;diary(flog);
 imctermite=ufread('@imctermite');
 Time=imctermite('./D*01*/*.raw',RC);
 Time.meta.ToolTip=li{jpar,2}; 
 Time.name=RC.name; Time.Y=single(Time.Y);
 %sparse(sum(reshape(~isfinite(Time.Y),size(Time.Y,1),[]),1))
 %for j2=1:size(Time.info,1);Time.info{j2,3}=datestr(Time.info{j2,3},'HH:MM:SS'); end

 eval(iigui({'Time','RC'},'SetInBaseC'))
 sdtm.store(['../' RC.name '.mat'],'Time')
 diary('off');sdtu.logger.link('open',flog)
end
end % loop on JIC list
elseif comstr(Cam,'stc')
%% #LoadSTC
 li=varargin{carg};carg=carg+1;
 RO=varargin{carg};carg=carg+1;
 c4=sdth.urn('iiplot(2).clone(4)');
 C2=c4.Stack{'PreSTC'};
 if isempty(C2)
 ta=struct('ColumnName',{{'Time','istart','istop'}},'table',zeros(length(li),3));
 C2=struct('X',{{[],[]}},'Xlab',{{{'Time','s',[]},'Out'}}, ...
      'Y',{cell(length(li),1)},'meta',struct); j0=0; 
 for j1=1:length(li)
  C1=readtable(li{j1},'DecimalSeparator','.');
  t=rem(datenum(C1{:,'date'}),1);
  C2.Y{j1}=C1{:,2:end};
  if j1==1
   C2.meta.fs=1/(diff(t([1 end]))/(length(t)-1)*24*3600);
   C2.X{1}=[0 1/C2.meta.fs]';
   st=setdiff(fieldnames(C1),{'Properties','Row','Variables'},'stable');
   C2.X{2}=st(2:end);
  end
  ta.table(j1,1)=datenum(C1{1,'date'});
 end
 ta.param.Time=struct('LabFcn', ...
         'sprintf(''%i(%s)'',jPar,datestr(val,''dd-mm:HH-MM-SS''))', ...
         'ShortFmt',1);
 ta.param.FileName={'@Time'};
 [~,i1]=sort(ta.table(:,1)); ta.table=ta.table(i1,:);C2.Y=C2.Y(i1);
 C2.Range=ta; C2.Ylab=2; % PreSTC
 stack_set(c4,'info','PreSTC',C2);
 end

 C3=curvemodel.SigEvt('init',C2);
 if any(strncmpi(RO.Do,'vel',3))
  C3.Source.X{2}(11,1:3)={'vel','m/s',[]}; 
  Y=C3.Source.Y(:,8);t=(0:length(Y)-1)'/C3.Source.meta.fs;
  it=find(diff(Y));
  C3.Source.Y(:,11)=interp1(t(it),gradient(Y(it))./gradient(t(it))*1000,t);
  C3.Source.Y(abs(C3.Source.Y(:,11))>200,11)=NaN;
 end
 if any(strcmpi(RO.Do,'station')) % Find train station
  RG=C3.Source.Range;
  RG.ColumnName{1,4}='pStation';  
  PosVel=zeros(size(RG.table,1),1);
  for jpar=1:size(C3.Range,1)
    C4=C3(:,:,jpar); it=find(C4.Y(:,11)<.1);
    if mean(C4.Y(:,11))>0; PosVel(jpar)=1;end
    RG.table(jpar,4)=mean(C4.Y(it,8));
  end
 end
 C3(:,:,~PosVel)=[]; % Keep trains going in the positive direction
 if ~isfield(RO,'tClip')
 elseif strcmpi(RO.tClip,'time')
   %% find matching trains
   c2=get(2,'userdata');Time=c2.Stack{'Time'}; 
   Time=curvemodel.SigEvt('init',c2.Stack{['Pre' Time.name]}); tb=Time.Source.Range; % Reinit
   ib=tb(:,'TrainType')~=find(strcmpi(tb.param.TrainType.choices,'Z20500'));  Time(:,:,ib)=[];
   
   ta=C3.Source.Range; 
   i3=sdtm.indNearest(tb(:,'Time'),ta.table(:,1));
   i4=find(sparse(i3,1,1)==1);[i5,i6]=ismember(i3,i4);
   C3(:,:,~i5)=[];Time(:,:,~ismember(1:size(tb.table,1),i4))=[];
   tc=C3.Source.Range;
   %figure(1);plot(tc(:,'Time'),'p');hold on;plot(tb(:,'time'),'+');hold off;
   c4=iiplot(4,';');iicom(c4,'curveinit','STC',C3);stack_set(c2,'curve','Time',Time)
   iicom(c4,'showd_rail.JicStcA')

 else
     dbstack; keyboard; 
  C3(:,:,RO.tClip)=[];
 end
 iicom(c4,'curveinit','STC',C3);iicom ch11
 if nargout>0; out=C3;end

else; error('Load%s',CAM)
end

elseif comstr(Cam,'case');[CAM,Cam]=comstr(CAM,5);
%% #Case : DOE commands to define case (boundary cond, ...)
model=varargin{carg};carg=carg+1;
RO=varargin{carg};carg=carg+1; if isempty(CAM);[CAM,Cam]=comstr(RO.Case,1);end

if comstr(Cam,'21ref')
 %% #Case.21ref : 22 port of reference that was in  sdtweb abr21 v21testab 

 model=feutil('setmat',model,d_rail('nmap.MatDb.PadAniso'));
 nmap=model.nmap; expM=RO.nmap; 
 RT=struct('V',[], ...
  'v',linspace(2,20,5829),'dt',1e-5, ...
 'Tdamp',{{2e-3 [0 0;3000 .05/5]; ...
    6000e-3 [0 0;3000 .05]}}, ...  % 6s is actually no change
 'TdampDown',[0 0;3000/.05*.1 1], ...% higher damping first
 'xstart',-300,'xend',2e4,...%'maxNout',200, ... %20/(80e-3)-300
 'CtcForm',13, ...
 'SaveFcn',@ChangeRayleigh, ... % where parameter shifts are implemented
 'profile',0,'stra',1);
 if ~isfield(model.info,'Vel');model.info.Vel=20;end
 RT.V=struct('X',{{[-1 .02 .047 1]'}},'Y',[2 2 model.info.Vel*[1 1]]'*[1 0]); %tdown and accel end
 if ~isKey(expM,'Ctc');expM('Ctc')=rail19('nmap.Ctc21'); end
 RT=sdth.sfield('addmissing',RT,expM('Ctc'));
 %RT.delta=20;RT.Fl=1e6; RT.Kc=-2.3e9;
 if isfield(model.info,'top')
    RT.xstart=model.info.top(1)+50;
    RT.xend=min(RT.xend,model.info.top(2)-30);
 end
'xxx tdamp2 3e3 .01'

 % Contact surface handled in wheel 
 if any(model.pl(:,1)==104)
  model=feutil('setmat 104 rho=0 nu=0',model); % Interrail space
 end
 %if ~isfield(model.info,'xgap');RT.xgap=[-7.55 7.55];end
 RT.FirstDown=-.01;
 %RT2.OutInd='cg=feplot('';'');opt.OutInd=fe_c(Case.DOF,cg.sel.Node,''ind'');';
 %RT2.OutputFcn='tout=t(1:10:end);';
 model.info=sdth.sfield('addmissing',RT,model.info); 
 out=model; 

elseif comstr(Cam,'pada')
 %% #Case.pada : enforced pad compression
 model=fe_case(model,'fixdof','base',sprintf('z==%.15g',min(model.Node(:,7))));
 n2=feutil('findnode z==',model,max(model.Node(:,7)));
 d2=struct('def',[zeros(size(n2,1)*2,1);ones(size(n2,1),1)], ...
     'DOF',[n2+.01;n2+.02;n2+.03],'curve',{{'Input'}},'KeepDof',1);
 model=fe_case(model,'DofSet','Top',d2);
 if strncmpi(model.name,'pada2',5)
   %% 
   model=fe_case(model,'fixdof','xsym','x==0 &z>0&z<.09 -DOF 1');
   model=fe_case(model,'fixdof','ysym','y==0 &z>0&z<.09 -DOF 2');
 end
 out=model;
elseif comstr(Cam,'dofsetsine')
 %% #CaseDofSetSine : port of Rafael's dofset see sdtweb dfr_ident case
 % Should be moved to sdtweb d_fetime Case.TopZ

 model.Node(:,5:7)=fix(model.Node(:,5:7)*1e5)/1e5;
   
   if ~isfield(RO,'Top'); RO.Top=sprintf('z==%.15g',max(model.Node(:,7)));end
   n1=feutil(['getnode' RO.Top],model);
   try;n1=sortrows(n1,[5 6 7],'descend');catch;n1=flipud(sortrows(n1,[5 6 7]));end
   tcell={'lab',    'SensId',  'X','Y','Z',      'DirSpec','unit';
       'Corner:z',n1(1)+.03,n1(1,5),n1(1,6),n1(1,7),'z','*1=mm'; % 
       'Top:RFz', n1(1)+.40,n1(1,5),n1(1,6),n1(1,7), ... % Driving resultant 
        'Fz{Resultant,"matid1 -fieldOut4","inelt{selface & facing>.8 0 0 1000}","[0 0 1]"}','*1e-0=N'; 
       };
   %     'resultant.{"matid1 -fieldOut4","inelt{selface & facing>.8 0 0 1000}","[0 0 1]"}','*1e-0=N'; 
   if ~isfield(RO,'Case');RO.Case='DofSet.Sine';end
   if contains(lower(RO.Case),'dofset')  
     %% #LoadCase.DofSet : enforced displacement using a given shape -3
     if strncmpi(RO.name,'unis',4) % traction
      data=struct('DOF',feutil('getdof',(1:3)'/100,n1(:,1)), ...
          'def',[zeros(2*size(n1,1),1);ones(size(n1,1),1)]);         
     else, error('define load'); 
     end
     data.type='trans';data.KeepDof=1;
     data.NLdata=struct('type','nl_inout','MexCb',{{d_fetime('@MBBryan')}});
     data.curve={'Curve'};
     model=fe_case(model,'DofSet','Input',data);
     r2=fe_case(model,'getdata','SimplePeriodicity');
     if ~isempty(r2) % Cant use MPC on DofSet
      i2=fe_c(r2.DOF(r2.slave),data.DOF,'ind');
      r2.slave(i2)=[]; r2.c(i2,:)=[];
      model=fe_case(model,'mpc','SimplePeriodicity',r2);
     end  
     if any(strcmpi(RO.CaseVal,'st3')) % StoreType3 
      i1=strcmpi(model.Stack(:,1),'pro');
      model.Stack{i1,3}.NLdata.StoreType=3; 
     end
   else, error('case %s',RO.Case);
   end
   %%
   % now define sensors for output
   model=fe_case(model,'SensDof -InFEM','Sensors',tcell);
   model=fe_case(model,'SensMatch radius 10','Sensors','groupall');
   NL=struct('type','nl_inout','slab',{{'Sensors:.*'}},'StoreType',1);
   model=stack_set(model,'pro','Observe',struct('il',999,'type','p_null', ...
       'NLdata',NL));  

   %% #LoadCase.curve Now add the time loading definition -3
   if contains(lower(RO.Case),'sine')||contains(lower(RO.Case),'tri')
     [~,r3]=sdtm.urnPar(['{' sprintf('%s,',RO.CaseVal{:}) '}'],'{}{A%ug,Nper%g,freq%ug}');
     st=sprintf('testeval %f*sin(2*pi*%f*t)',r3.A(1),r3.freq(1));%Strain % not used
   end
   model=fe_curve(model,'set','Curve',st); %define loadramp
   RO.nmap('CurModel')=model;out=[];
elseif comstr(Cam,'period')
  %% #CasePeriod : 2023 computation of periodic response
  model=fe_case(model,'remove','RailEdge');
  model.Elt=feutil('removeElt eltnamecelas & innode{x==300|x==-300}',model);
  model=fe_cyclic('build -1 600 0 0',model);
  RO.nmap('CurModel')=model;out=[];

elseif comstr(Cam,'anatraj')
  %% #CaseAnaTraj : analytical trajectories for validation
  [~,RO]=sdtm.urnPar(CAM,'{ty%s}:{t%g,x%g,z%g}');
  %cf=feplot;mo1=cf.mdl.GetData;

   % sdtweb rail19 nmap.mat.set
  %cf.sel='matid 7  11 104 4 5'
  i1=feutil('findnode matid 7 11 104 4 5',model);
  d1=feutilb('geomrb',model,[0 0 0],feutil('getdof',i1,(1:3)'/100));
  d1=feutilb('placeindof',model.DOF,d1);
  if isfield(RO,'z')
    d1.def=d1.def(:,3)*RO.z(:)'; d1.data=RO.t(:);
  end
  out=d1;
elseif comstr(Cam,'none');out=model;
else; error('Case%s',CAM);
end

elseif comstr(Cam,'mesh');[CAM,Cam]=comstr(CAM,5);
%% #Mesh : mesh loading/generation 
        
sdtu.logger.doing('d_rail(''Mesh%s'')',CAM) 
if comstr(Cam,'db');
 %% #MeshDb : database configurations

 PA=sdtroot('PARAMVh'); 
 if nargin==2&&isa(varargin{2},'vhandle.nmap');PA.nmap=varargin{2}; end
 if ~isfield(PA,'nmap');PA.nmap=vhandle.nmap;end;projM=PA.nmap;
 dbM=useOrDefault(projM,'Map:Sections',[],'d_rail');projM('Map:Sections')=dbM;
 sliceM=useOrDefault(projM,'Map:Slice',[],'d_rail');projM('Map:Slice')=sliceM;
 if ~isKey(dbM,'U30.ra')
   %% rail sections init
   f2=d_rail('wd','U30_Sections.mat'); 
   r1=load(f2);
   if isfield(r1,'sections')
    r2=[reshape(r1.sections.keys,[],1) reshape(r1.sections.values,[],1)];
    if strcmpi(r2{1},'Wheel');dbM('Wheel')=r2{1,2};r2(1,:)=[];end
    if ~strncmpi(r2{1},'u30',3)
      r2(:,1)=cellfun(@(x)['U30.' x],r2(:,1),'uni',0);
    end
    dbM.append(r2)
   end
 end
 if ~isKey(dbM,'WheelCut') % Initialize DB
   d_rail('MeshWheelCut',dbM);
 end

 if nargout>0; 
  st=CAM(4:end);
  if ~isempty(st)
     out=useOrDefault(dbM,st,[],sliceM,'getvalue');
  else
     out=projM;
  end
 else; % Display database contents 
   [~,RM]=sdtm.urnPar(CAM,'{}{}');
   if isfield(RM,'Other')&&any(sdtm.regContains(RM.Other,'imgen','i'))
     %% generate images % d_rail meshdb{ImGen}
     li=[dbM.keys' dbM.values'];
     sdtroot('SetProject',struct('PlotWd',fullfile(sdtdef('tempdir'),'sdtdemos/rail'), ...
         'Report','RailImages.docx'))
     
     for j1=1:size(li,1)
      r1=li{j1,2};
      if isfield(r1,'Elt')
       mo1=r1; mo1.name=li{j1,1};
       cf=feplot(mo1);iimouse('resetview')
       sdth.os(cf,'d.',{'FiPro','LgMdlName'},'p.',{'FnM'});
       feplot(cf);r2=comgui('imwrite',cf);
       [~,fname,ext]=fileparts(r2.Children{1}.FileName);
       li{j1,3}=sprintf('<img src="./_images/%s" alt="%s" width="200"/>',[fname ext],fname);
      end
     end
     fprintf('%s\n',li{:,3});
   else
     asTab(vhandle.tab(dbM));
   end
 end

elseif comstr(Cam,'pad')
%% #MeshPad
if comstr(Cam,'pada2')
 %% #MeshPadA2 from STL geom quater mesh for faster validation -3
 mo1=fe_gmsh(['read' d_rail('wd','vv16191_2D3.msh')]);
 mo1.Elt=feutil('selelt eltname==tria|eltname==quad',mo1);
 mo1.Node(:,5)=0;mo1.Node(:,5:7)=mo1.Node(:,[5 7 6]);
 mo1=feutil('extrude 3 .03 0 0',mo1);
 mo1=feutil('lin2quad',mo1); mo1.name='PadA2';
 mo1.Elt=feutil('set groupall matid 1 proid 1',mo1);
 mo1.pl=m_elastic('dbval steel');mo1=p_solid('default;',mo1);
 mo1.Node(:,2:3)=0;
 out=mo1; 
elseif comstr(Cam,'pada')
 %% #MeshPadA from STL geom -3
 mo1=fe_gmsh(['read' d_rail('wd','vv16191_2D.msh')]);
 mo1.Elt=feutil('selelt eltname==tria|eltname==quad',mo1);
 mo1.Node(:,5)=0;mo1.Node(:,5:7)=mo1.Node(:,[5 7 6]);
 mo1=feutil('extrude 18 .01 0 0',mo1);
 mo1=feutil('lin2quad',mo1);mo1.name='PadA';
 mo1.Elt=feutil('set groupall matid 1 proid 1',mo1);
 mo1.pl=m_elastic('dbval steel');mo1=p_solid('default;',mo1);
 mo1.Node(:,2:3)=0;
 out=mo1; 
elseif comstr(Cam,'pads')
 %% #MeshPadS very simple coarse volume -3
 [~,RM]=sdtm.urnPar(CAM,'{}{pad%s,lc%s}');
 if ~isfield(RM,'lc');RO.lc='20';end
 mo1=feutil('objecthexa 9 9',[0 0 0;eye(3)],feutil(['refineline' RM.lc],[0 140]), ...
     feutil(['refineline' RM.lc],[0 181]),[0 9]);
 mo1.pl=fe_mat('convertSIMM',d_rail('nmap.MatDb.Pad'));
 mo1=p_solid('default',mo1); mo1.unit='MM';
 [a,b]=moe23(['Pad' RM.pad]);

 NL=struct('type','nl_inout','lab','uMaxw','MatTyp',{{1}},'keepLin',1, ...
   'StoreType',3, ... % Just along z
  'adofi',[],'MexCb',{{nlutil('@uMaxw')}}, ...
  'Fu',b);
mo1=feutil('setpro 9 in-3',mo1,'NLdata',NL);
out=mo1;

else
 %  sdtweb cbi20b SncfMeshRahssta
 model=varargin{carg};carg=carg+1;
 mo2=model;mo2.Elt=feutil('selelt proid 9 & seledgeall',model);
 i1=mo2.Elt(2:end,1:2);
 NNode=sparse(mo2.Node(:,1),1,1:size(mo2.Node,1));i2=full(NNode(i1));
 i1(abs(mo2.Node(i2(:,1),7)-mo2.Node(i2(:,2),7))<1,:)=[];i2=full(NNode(i1));
 r1=reshape(mo2.Node(i2,7),[],2);i3=r1(:,2)>r1(:,1); i2(i3,:)=i2(i3,[2 1]);
 r1=reshape(mo2.Node(i2,7),[],2);
 %cf=feplot(model);cf.sel='matid9';fecom('shownodemark',model.Node(i2(:,1),1));
 model.Node(i2(:,2),7)=model.Node(i2(:,1),7)-9; % pad thickness ?
 out=model;
end
 %% #MeshWheel : commands -2

elseif comstr(Cam,'wheelcut')
 %% #MeshWheelCut : append 2D section in x-z plane -3
   dbM=varargin{carg};carg=carg+1;
   % get a ray line on AXE
   model=dbM('Wheel');mo1=model; 
   mo1.Elt=feutil('selelt proid1',mo1); mo1.Elt=feutil('selelt selface',mo1);
   mo1.Node=feutil('getnodegroupall',mo1);
   mo1.Elt=feutil('selelt innode{y==max(y)}',mo1);
   mo1.Node=feutil('getnodegroupall',mo1); mo1.Elt=feutil('selelt seledge',mo1);
   mo1=feutil('joinall',mo1);
   mo1.Elt=feutil('divideingroups',mo1);   mo1.Elt=feutil('selelt group1',mo1);
   mo1.Node=feutil('getnodegroupall',mo1);
   r1=feutilb('geofindcircle',mo1,struct('nodes',mo1.Node(:,1)')); r1=r1{1};
   n1=mo1.Node(1,:);
      
   % ok now gen a node set with angular threshold and then exact line position
   n2=feutil('getnode proid1 8',model); % ROUE
   r2=n2(:,5:7)-reshape(r1.Origin,1,3);
   r0=n1(1,5:7)-r1.Origin;
   bas=basis(r1.normal,r0);
   r4=(r2-r0)*bas;   
   
   n3=n2(r4(:,3)>0&r4(:,2)>=0,1);
   n4=n2(abs(r4(:,3))<1e-3,1);
   
   % do selection to recover profile section elements
   mo1=model; %mo1.Node=feutil('getnodegroupall',mo1);
   mo1=feutil('addsetnodeid',mo1,'sectors',n3);
   mo1=feutil('addsetnodeid',mo1,'profile',n4);
   mo1.Elt=feutil('selelt proid1 8 & withnode{setname sectors} & selface & innode{setname profile}',mo1);
   mo1.Node=feutil('getnodegroupall',mo1);
   if ~isfield(r1,'profile')
     load(d_rail('wd','ProfWheel_U30_24.mat'),'n1');
     n1(:,3)=0;n1=[n1(:,2) n1(:,3) -n1(:,1)];figure(1);plot(n1(:,1),n1(:,3))
     r1.profile=n1;% [r theta z] 
   end
   mo1.info=r1;
   dbM('WheelCut')=mo1; 
   
elseif comstr(Cam,'wheel')
 %% #MeshWheel_DO -3
 RO=varargin{carg};carg=carg+1;
 mo1=useOrDefault(RO.projM,RO.wfrom,[],{'Map:Sections'});
 r1=mo1.info; % Origin normal 
 if ~isKey(RO.projM,'CbStickWheel')
  % CbStickWeel is used after refinement 
  RS=struct('sel',[ 'inElt{ProNameWheel & selface&innode{z<60}&facing >.9 0 0 -5000}'],'distFcn',[]);
  RS.distFcn=[];%lsutil('gen',[],{struct('shape','sphere','rc',l*5,'xc',l*1.5,'yc',l*.5,'zc',(5+1)*l)});
  RO.projM('CbStickWheel')={@lsutil,'SurfStick','$projM',RS};
 end
 % ProNameRail&selface
 RO.Ctc=struct('slave','inNode{proid2}', ...
   'master','proid3','ProId',3, ...
   'InitUnl0','rail19@InitCqWheel', ...% 'd_contact@surfStick'
   'StoreType',3,'MAP','tan1dx', ...
   'Fu','Kc 1e+15 stepx 0', 'Integ',[2], 'subtype',[2],'distFcn',[]);
 RO.Ctc.slave=['ProNameRail&selface&facing >.9 0 0 1e4&innode {distfcn"{box{' ...
     sprintf('%g %g %g,%g %g %g',[mean(RO.top) 7.7312   84.505],[diff(RO.top)/2 25 5]) ...
     ',1 0 0,0 1 0,0 0 1}}"}'];
 % xxx mo2=feutil(sprintf('setpro 3 Integ=%i Match -2',RW.integ),mo2);

 if length(RO.wref)>6; [u1,u2,RO.rLen]=comstr('coarse',[-25 2],RO.wref,lower(RO.wref));
 else; RO.rLen=[];
 end
%  cinM=RO.projM('Map:Cin');cinM('gr:Wheel')={'wfrom','wref','rLen','Lc','ctcSurf'}
   
 %% great now regen with base angular step   
  %    mo2=feutil(sprintf('rev %i o %.15g %.15g %.15g 360 %.15g %.15g %.15g',...
  %     length(r1.line),r1.Origin,r1.normal),mo1);
   % starts at horizontal
   if comstr(RO.wref,'coarse1')
    %% #MeshWeelCoarse1 Very coarse with few contact element -3
    if isfield(RO,'Lc')&&RO.Lc(1)>50
      r5=unique([setdiff(0:30:360,90) 89:92])/360;
    else
      r5=unique([setdiff(0:10:360,90) 89:.5:92])/360;
    end
    mo1.Node(:,7)=r1.Origin(3);
    mo2=feutil(sprintf('rev 0 o %.15g %.15g %.15g 360 %.15g %.15g %.15g',...
     r1.Origin,r1.normal),mo1,r5);

    elt=feutil('selelt selface',mo2);
    n1=feutil('getcg',mo2.Node,elt);
    i1=n1(:,1)>r1.Origin(1)-20& n1(:,1)<r1.Origin(1)+30&n1(:,2)>-10&n1(:,2)<10&n1(:,3)<100;
    %fecom('shownodemark',elt(i1,1:4))

    %[~,i1]=min(abs(n1(:,1)-r1.Origin(1))+abs(n1(:,2))+abs(n1(:,3)-85.02));
    mo2=feutil('addelt',mo2,'quad4',[elt(i1,1:4) ones(nnz(i1),1)*[3 3]]);
    %feplot(mo2);fecom('showfipro');
    mo2.Stack={};
    mo2.pl(~ismember(mo2.pl(:,1),[1 3 8]),:)=[];
    mo2.il(~ismember(mo2.il(:,1),[1 3 8]),:)=[];
    RO.projM('CbCtcGen')={@ctc_utils,'generatecontactpair','$projM',RO.Ctc};

   RD=struct('shape','Poly','Type','RevLine','isClosed',1, ...
     'Node',[(1:size(r1.profile,1))'*[1 0 0 0],r1.profile(:,[2 3 1])+[r1.Origin(1) 0 r1.Origin(3)]],'orig',r1.Origin,'axis',r1.normal);
   RD.orig(2)=0;
   li=feval(lsutil('@dToPoly'),'init',RD);
   if isfield(RO,'Debug')&&sdtm.Contains(RO.Debug,'ShowProfWheel')
    cf=feplot(mo2);cf.sel='innode{x>-180}';
    cf=feplot;lsutil('viewls',cf,li);fecom showCbTR; set(cf.ga,'clim',[-10 10])
    fecom('shownodemark',RD.Node(:,5:7),'marker','o')
   end
   % avoid wheel rotation 
   n1=sortrows(feutil('getnode z== & y==',mo2,mo2.info.Origin(3),mo2.info.Origin(2)),5);
   mo2=fe_case(mo2,'mpc','FixRot',struct('c',[1 -1],'DOF',n1([1 end],1)+.03,'slave',2));
   mo2.info.distFcn=li.distFcn;mo2.info=sdtm.rmfield(mo2.info,'line','profile','radius');
    out=mo2;
    return;
   elseif strncmpi(RO.wref,'fine',4) 
    %% #MeshWheelFine fairly large number of elements -3
    r5=[linspace(0,60,65*60/360) linspace(60,120,2.7*65*60/360) linspace(120,360,65*280/360)]/360;
    mo2=feutil(sprintf('rev 0 o %.15g %.15g %.15g 360 %.15g %.15g %.15g',...
     r1.Origin,r1.normal),mo1,unique(r5));
    y1=[-33.75 39.5];y1=[-10 10];
    x1=r1.Origin(1)+[-20 20];
    st1=sprintf('selface & withnode{y>%.15g & y<%.15g & x>%.15g&x<%.15g&z<2*min(z)} ',y1,x1);
    %st1=sprintf('withnode{y>%.15g & y<%.15g & x>%.15g&x<%.15g&z<124} ',y1,x1);
    mo2=fe_shapeoptim('refinehexasurf',mo2,st1);
    elt=feutil(['selelt' st1],mo2);
    mo2=feutil('addelt',mo2,feutil('set groupall matid 3 proid 3',elt));
    'xxx check radius liRad'
    out=mo2;
   else
   % #MeshWheelCoarse -3
   % @GV : detect sector and verify that generation by repetition will be correct
   % @GV : O:\sdtdata\dynavoie\rail19\profil_roue_castem.mat 
   %       subfunction that sets the radius of any point on the exact profile

 % n1=feutil('getNode inelt{setname C_RAIL}',model);y1=[min(n1(:,6)) max(n1(:,6))];
   % cannot coarsen profile easily
%    cf.sel=sprintf('withnode{y>%.15g & y<%.15g & x<%.15g}',y1,-1.05*max(n1(:,5)))
%    mo3=mo1;
%    [mo1.Elt,mo3.Elt]=feutil(sprintf('removeelt withnode{y>%.15g & y<%.15g & x<%.15g}',y1,-1.05*max(n1(:,5))),mo1);
%    mo3.Elt=feutil('selelt seledge',mo3)
%    mo3.Node=feutil('getnodegroupall',mo3);
    %% Obsolete version replace wheel
    %cf.sel=sprintf('selface & withnode{y>%.15g & y<%.15g & z<2*min(z)} ',y1)
    for j1=1:RO.rLen-1
     st1=sprintf('selface & withnode{y>%.15g & y<%.15g & z<2*min(z)} ',y1);
     mo2=fe_shapeoptim('refinehexasurf',mo2,st1);
    end
    mo1=abaqus('resolveset',model); % command that generates explicit sets
    %  mo3=feutilb('submodel',mo1,'proid1 8'); % removed
    %mo1=feutilb('submodel',mo1,'withoutnode{proid1 8}'); % kept
   
    % only recast sets ROUE AXE, C_ROUE
    mo2.Stack={};   mo2=feutil('removematpro-unused',mo2);
    mo2=feutil('addset eltid',mo2,'AXE','proid1');
    mo2=feutil('addset eltid',mo2,'ROUE','proid8');
   
    % regen contact set for wheel
    n1=feutil('getNode inelt{setname C_RAIL}',model);
    y1=[min(n1(:,6)) max(n1(:,6))];
  
    n2=feutil(sprintf('getnode inelt{selface & withnode{y>=%.15g & y<=%.15g}}',y1),mo2);
    n2=n2(n2(:,7)<min(n2(:,7))*1.1,:);
    [u1,mo2.Elt]=feutil('eltidfix;',mo2);
    mo2=feutil('addsetfaceid',mo2,'C_ROUE',sprintf('selface & withnode{nodeid %s}',num2str(n2(:,1)')));
   
    % add to base model
    mo1=feutilb('combinemodel-compatmatpro',mo1,mo2);
    mo1=stack_set(mo1,'info','wheel_geom',r1);
   
    %% now map profile for accurate gap
    f1=sdtu.f.safe('@sdtdata/rail19/INP/profil_roue_castem.mat');
    mo1=feval(t_exp19('@liRad'),'init',mo1,f1);  
    out=mo1;

   end
      
elseif comstr(Cam,'railfromcontour')
 %% #d_rail('MeshRailFromContour'); -2
 %% ToDo25  sdtweb d_visco 'nl_mesh contour'
 if carg>nargin;f1='@d_rail.m/Rail_UIC60.stp';
 else; f1=varargin{carg};carg=carg+1;
 end
 if carg<=nargin;RO=varargin{carg};
 else
    %RO=struct('Run','-1 -order 2 -clmax30 -clim6 -v 1');
    RO=struct('quad',1,'lc',15,'spline',1,'ntol',1e-4); % sxxx algo
    %RO.algo='delquad'
    %RO.algo='quadqs'
    %RO.algo='front2d'
    %RO.algo='initial2d'
    RO.algo='meshadapt';
    RO.GMSH.Mesh=struct('Algorithm',5, ...
    'RecombinationAlgorithm',0,'RecombineAll',1);
 end

% mo1=fe_gmsh('write',sdtu.f.safe(f1),RO);
if ~contains(Cam,'qcut')
 mo1=nl_mesh('contour clmax30',sdtu.f.safe(f1),RO); 
else
 % test: use lsutil cut to get a quad dominant mesh, pretty good, but robustness to handle
 mo1=nl_mesh('contour qcut qlc1',sdtu.f.safe(f1),RO);
end

f1=strrep(d_rail('wd','U30_Sections.mat'),'U30','UIC60');
if ~exist(f1,'file');sections=vhandle.nmap;st1={};else; load(f1,'sections');st1={'-append'};end
sections('ra')=struct('ToolTip','UIC60 rail section','value',mo1);
sdtm.save(f1,'sections',st1{:});

if 1==2
  %% pseudo wheel
  load(f1,'sections');
  %r1=load(strrep(f1,'UIC60','U30'));mo1=r1.sections('Wheel');sections('Wheel')=mo1;
  % abs(LI.wheelsetDim.fbdist/2)+abs(LI.wheelsetDim.fbpos)
  mo1=sections('Wheel');
  mo1.Node(:,5:7)=mo1.Node(:,5:7)+[170.375 -717.15-40.35 -5.4458e+02];
  i1=mo1.Node(:,6)>-600;
  mo1.Node(i1,6)=-600+(mo1.Node(i1,6)+600)/(600-40)*600;
  max(mo1.Node(:,6))
  mo1.meta.nomrad=460; mo1.meta.bas='Mws';
  n1=[0 -(abs(LI.wheelsetDim.fbdist/2)+abs(LI.wheelsetDim.fbpos)) -mo1.meta.nomrad];
  n1=feutilb('addnode-nearest -epsl 20',mo1.Node,n1);n1=mo1.Node(mo1.Node(:,1)==n1,:);
  elt=feutil('geolinetopo',mo1,struct('starts',n1(1),'dir',[1 0 0],'cos',.8));
  elt=[elt{1}(1:end) elt{1}([2:end 1])];elt(:,3:4)=499;
  mo1=feutil('addelt',mo1,'beam1',elt);
  mo1=feutil('setpro',mo1,'d_rail(nmap.ProDb.prwLine)');
  mo1=feutil('setmat',mo1,'dyn_mesh(matdb{499,prwLine})');
  mo1.Elt=feutil('set sel matid 401 proid 401',mo1,'matid8');
  mo1.Elt=feutil('set sel matid 402 proid 402',mo1,'matid1');
  mo1.Elt=feutil('set group 2 matid 498 proid 498',mo1);
  mo1=feutil('setpro',mo1,'d_rail(nmap.ProDb.prwEulSurf -name prwEulSurf)');
  mo1=feutil('setmat',mo1,'m_elastic(dbval 401 Steel -name Wheel)');
  mo1=feutil('setmat',mo1,'m_elastic(dbval 402 Steel -name Shaft)');
  mo1.bas=[1 1 0   0 0 0   1 0 0  0 -1 0   0 0 -1
           2 1 0   n1(5:7) 1 0 0  0 -1 0   0 0 -1];
  mo1.pl(mo1.pl(:,1)<400,:)=[];
  mo1.il(mo1.il(:,1)<400,:)=[];
  mo1=p_solid('default;',mo1);
  basM=mo1.nmap('Map:BasName');
  append(basM,{'ws',1;'w',2});
  feplot(mo1);axis on; fecom(';showfipro;colorfacealpha.2;view4')
  fecom('showbas{deflen,50,arProp"linewidth,2"}')

  sections('Wheel')=mo1; sdtm.store(f1,'sections>sections')
end

 if nargout==0;
   feplot(mo1);sdtweb('_link','fecom shownodemark groupall');
 end


elseif comstr(Cam,'railtop')
%% #MeshRailTop_For_Contact -2
model=varargin{carg};carg=carg+1;
RO=varargin{carg};carg=carg+1;

if isfield(RO,'sel')

 if ~isfield(RO,'topCoarse')||isequal(RO.topCoarse,0)||isequal(RO.topCoarse,'fine')|| ...
         (ischar(RO.topCoarse)&&strncmpi(RO.topCoarse,'fin',3))% refine
     model=fe_shapeoptim('RefineHexaSurf',model,RO.sel);
 end
 elt=feutil(['selelt' RO.sel],model);
 %% if multi-layer of 104 adjust to 1 layer (expanding soft joint problem)
 i1=elt(:,5)==104;r1=elt(i1,:);i3=[];
 if ~isempty(r1) % If gap present fill it
  NNode=sparse(model.Node(:,1),1,1:size(model.Node,1));
  [r2,i2]=min(model.Node(NNode(r1(:,1)),[5 6])*[1;1]);
  mo2=model;mo2.Elt=[elt(1,:);r1]; 
  i2=feutil('geolinetopo',mo2,struct('starts',r1(i2),'dir',[0 1 0],'cos',.5));
  i2=feutil('geolinetopo',mo2,struct('starts',i2{1},'dir',[1 0 0],'cos',.5));
  i2=horzcat(i2{:})';i3=[];
  if 1==2
   % make flat over two edges (bad idea drop not seen)
   mo2.Elt=feutil('addelt','quad4',[i2(1:end-1,1) i2(2:end,1) i2(2:end,end) i2(1:end-1,end)]);
   mo2.Elt(1,end+1:size(elt,2))=0; 
   elt=[elt(~i1,:);mo2.Elt(2:end,:)];
  elseif 1==1 
   NNode=sparse(model.Node(:,1),1,1:size(model.Node,1));
   i3=NNode(i2(:,2:end-1));
  end
 end
 % now add and make sure that the orientation is correct
 elt(2:end,5:6)=2; 
 elt(1,8)=-1; % contact surface is display only'
 mo1=model;mo1.Elt=elt; mo1.Elt=feutil('orient 1 n 0 0 10000;',mo1);
 model=feutil('addelt',model,mo1.Elt);
 model=d_rail('MeshRailDist',RO.projM,model);
 if ~isempty(i3)
  % make a dip to that contact is lost
  model.Node(i3,7)=model.Node(i3,7)-3; %
  'xxx shapeoptim';
 end
 1;
 
else
%% early version
n1=feutil('getnode proid2',model);
sdtw('_ewt','obsolete ? ')
if min(n1(:,5))>min(RO.Cz.Y(:,1))
  % contact area does not cover trajectory
  st1=sprintf('matid 7 & selface & facing >.5 0 0 1e5 & innode{z>%g}',max(n1(:,7))-5);
  %cf.sel=st1;
  model.Elt=feutil('removeelt proid 2',model);
  elt=feutil(['selelt' st1],model);
  %% need to do a closure gap
  mo2=model;mo2.Elt=elt; mo2.Elt=feutil('selelt seledge',mo2);
  i1=mo2.Elt(isfinite(mo2.Elt(:,1)),1:2);
  n1=feutil('getnode',mo2,i1(:,1));
  n2=feutil('getnode',mo2,i1(:,2));
  [un1,i2]=max(abs(n1(:,5:7)-n2(:,5:7))');n1(i2==1,:)=[];n2(i2==1,:)=[];
  i2=abs(n1(:,5)-min(n1(:,5)))<50|abs(n1(:,5)-max(n1(:,5)))<50;
  n1(i2,:)=[];n2(i2,:)=[];
  r1=sortrows(round(unique([n1;n2],'rows')*1000),[5 6])/1000;
  i2=reshape(r1(:,1),[],2);
  elt(end+(1:size(i2,1)-1),[4 3 2 1])=[i2(1:end-1,1) i2(2:end,1:2) i2(1:end-1,2)];
  % Now add   
  i1=isfinite(elt(:,1));elt(i1,5:6)=2; elt(i1,7:end)=0;elt(1,8)=-1;
  model=feutil('addelt',model,elt);
  % cf=feplot(model);cf.sel='proid2';fecom showmap
end
end
 [eltid,model.Elt]=feutil('eltidfix;',model);
 r1=stack_get(model,'','Contact','g');
 if ~isempty(r1)
  model=feutil(sprintf('addset EltId -ID%i',r1.il(6)),model,'slave_Contact','proid 2');
 end
 out=model;
if nargout==0;
    cf=feplot(2);cf=feplot(out);fecom('showfipro');
end

elseif comstr(Cam,'gap');[CAM,Cam]=comstr(CAM,4);
%% #MeshGap -2

li={ ...
'CER',struct('h',5,'E',310e9,'nu',.25,'rho',3000,'Elim',9e12),'Alumine C799'
'EPC',struct('h',15,'E',30e9,'nu',.33,'rho',2100,'Elim',495e6),'Durostone'
'PA11',struct('h',30,'E',.18e9,'nu',.4,'rho',1049,'Elim',34e6),'Polyamide 11'
'Air',struct('h',30,'E',1e3,'nu',.4,'rho',1e-3,'Elim',9e12),'Air'
  };
if nargout==0
 disp(comstr(li,-30,struct('NoClip',1)))
end
if carg>nargin
 % Return material list
 for j1=1:size(li,1);li{j1,2}.name=li{j1,3};end
 out=containers.Map(li(:,1),li(:,2));
 return
end
model=varargin{carg};carg=carg+1;

% To mesh gap first find the two surface around the air
st='matid 7 & selface & facing >.9 10000 0 53 & innode {x>-8 & x<-7}';
%cf.sel=st;
mo1=model;mo1.Elt=feutil(['selelt ' st],mo1);
mo1=feutil('extrude 3 5 0 0',mo1);mo1.Elt=feutil('set group 1 matid 104 proid 104',mo1);

mo2=feutil('addelt',model,mo1.Elt);mo2.Node=mo1.Node;feplot(mo2); fecom showfipro
out=mo2;
elseif comstr(Cam,'build_sections');
%% #MeshList.Build_sections (init submodel map if not loaded from Sections.mat) -2 
 model=varargin{carg};carg=carg+1;
 RO=sdth.sfield('addselected',RO,model,{'pl','il','unit','Stack'});
 RO=stack_rm(RO,'','#G.*');RO=stack_rm(RO,'set','');
 dbM=containers.Map;
 % xxx u33, u60, u50 rail sections
 % eu102, 
 % sdtweb _textag ra+s % should contain more documentation
 st={'ra+s','selface & innode {x==-1369}','Rail U33 + sleeper'
     'ra','innode{x<=-1054}&selface&innode{x==-1054}','Rail U33 '
     'e','innode{x<=-2.5}&selface&innode{x==-2.5}&matid~=1 2 3 8','Eclisse U102'
     'ra+e','innode{x<=-7.5}&selface&innode{x==-7.5}','Rail + eclisse'
     'ra+se','innode{x<=-162.2}&selface&innode{x==-162.2}','Rail + sleeper+eclisse'
     'ra+sbe','innode{x>=-259 & x<=-211}&matid~=1 2 3 8','Rail + sleeper+eclisse bolt'
     'ra+be','innode{x>=-259 & x<=-211}&matid~=1 2 3 8 & proid~=9 10','Rail+eclisse bolt'
     };
 for j2=1:size(st,1)
  r2=struct('name',st{j2,1},'sel',st{j2,2},'Elt',[]);
  r2.Elt=feutil(['selelt',r2.sel],model);
  r2.Node=model.Node;r2.Node=feutil('getnode groupall',r2);
  r2.Node(:,5)=r2.Node(:,5)-min(r2.Node(:,5));
  if strcmpi(r2.name,'ra+se')||strcmpi(r2.name,'ra+e')
   % use the coarse mesh for top  
   r2.Elt=feutil('removeelt innode {z>58}',r2);
   r3=dbM('ra');r3.Elt=feutil('selelt innode {z>58}',r3);
   r3.Node=feutil('getnode groupall',r3);
   r2=feutil('addtest Merge -noori;',r2,r3);
  elseif strcmpi(r2.name,'ra+sbe')
   % use the coarse mesh for top  
   r2.Elt=feutil('removeelt innode {z>58}',r2);
   r3=feutil('extrude 0 1 0 0',r3,[0 12 24 36 48]);
   r2=feutil('addtest Merge -noori;',r2,r3);
   
  elseif strcmpi(r2.name,'ra+be')
   % use the coarse mesh for top  
   r2.Elt=feutil('removeelt innode {z>58}',r2);
   
   r2=feutil('addtest Merge -noori;',r2,r3);
  end
  
  dbM(r2.name)=r2;
 %% #MeshList.WheelSection : add wheel section to list -3
 mo2=model;mo2.Elt=feutil('selelt proid 1 8 3',mo2);mo2.Stack=[];
 mo2.Node=feutil('getnode groupall',mo2);
 dbM('Wheel')=mo2; 
 save(f2,'-struct','RO')
end
elseif comstr(Cam,'case');[CAM,Cam]=comstr(CAM,5);
%% #MeshCase : deal with loading strategy xa/u za/u
model=varargin{carg};carg=carg+1;
model=fe_case(model,'stack_rm','DofLoad');
model=fe_case(model,'stack_rm','DofSet');
if comstr(Cam,'xazu')
 %XAZU : horizontal acceleration load and vertical disp
  mo1=fe_case(model,'reset');mo1.Elt=feutil('selelt proid 1 8',model);
  mo1.name=''; mo1=fe_case(mo1,'assemble -matdes 2 NoT -SE');
  d1=struct('def',sum(mo1.K{1}(:,fe_c(mo1.DOF,.01,'ind')),2),'DOF',mo1.DOF);
  d1.name='Mx';
  model=fe_case(model,'DofLoad','Xa',d1);
  i1=feutil('findnode y<-110 & z>638',model);
  i2=i1; %i2=feutil('findnode inelt{ withnode{proid1}}',model);
  d1=struct('def',ones(size(i1)),'DOF',i1+.03);
  model=fe_case(model,'DofSet','Zu',d1);
elseif comstr(Cam,'xaza')
 %% horizontal and vertical load
  mo1=fe_case(model,'reset');mo1.Elt=feutil('selelt proid 1 8',model);
  mo1.name=''; mo1=fe_case(mo1,'assemble -matdes 2 NoT -SE');
  d1=struct('def',sum(mo1.K{1}(:,fe_c(mo1.DOF,.01,'ind')),2),'DOF',mo1.DOF,'name','Mx');
  model=fe_case(model,'DofLoad','Xa',d1);
  i1=fe_c(mo1.DOF,.03,'ind'); 
  d1=struct('def',sum(mo1.K{1}(:,i1),2),'DOF',mo1.DOF,'name','Mz(117 kN)');
  d1.def=d1.def/sum(d1.def(i1))*-117e6; %fe_mat('convertSIMM')
  model=fe_case(model,'DofLoad','Za',d1);
  
elseif comstr(Cam,'xczc')
 %% 2024 reimplement
elseif comstr(Cam,'xuzu')
 %% Enforce x and z motion of bearing 
 i1=feutil('findnode y<-110 & z>638',model);
 i2=i1; %i2=feutil('findnode inelt{ withnode{proid1}}',model);
 d1=struct('def',[ones(size(i2))*[1 0];ones(size(i1))*[0 1]],'DOF',[i2+.01;i1+.03]);
 model=fe_case(model,'remove','TrainWeight');
 model=fe_case(model,'DofSet','XuZu',d1);
end
out=model;

elseif isempty(Cam)&&(nargin>1||isfield(varargin{2},'rail'))

elseif comstr(Cam,'raildist');
 %% #MeshRailDist : distance to rail (force clean) 
 if isa(varargin{carg},'vhandle.nmap');projM=varargin{carg};carg=carg+1;end
 if ~isKey(projM,'RailDist')||isempty(projM('RailDist'))
  %d_rail('MeshRailDist',projM)   
  f2=d_rail('wd','Profil_RAIL.blk');mo2=nasread(f2);
  mo2.Node=feutil('getnodeGroupall',mo2);
  n1=mo2.Node(:,5:7); mo2.Elt(end+1,1:2)=[5094 5141];
  mo2.orig=min(n1);mo2.orig(2)=max(n1(:,2));n2=repmat(mo2.orig,size(n1,1),1);
  a=-atand(1/20);% 1/20 rail tilt
  n1=(mo2.Node(:,5:7)-n2)*[1 0 0;0 cosd(a) sind(a);0 -sind(a) cosd(a)]+n2;
  fecom('shownodemark',n1,'markersize',5)
  RD=struct('shape','Poly','Type','ExtLine','Node',[mo2.Node(:,1:4) n1],'axis',[1 0 0],'Elt',mo2.Elt);
  li=feval(lsutil('@dToPoly'),'init',RD); 
  projM('RailDist')=li;
 else;
    li=projM('RailDist');
 end
 if carg<=nargin
  mo1=varargin{carg};carg=carg+1;
  out=lsutil('surfstick',mo1,struct('sel','proid2','distFcn',li.distFcn));
 elseif ~sdtm.Contains(Cam,'back')% if isfield(RO,'Debug')&&sdtm.Contains(RO.Debug,'ShowProfWheel')
  cf=feplot; cf.sel='matid 7 104';
  lsutil('viewls',cf,li);set(cf.ga,'clim',[-30 30])
  fecom('shownodemark',li.Node(:,5:7),'markersize',5)
  mo1=cf.mdl;
  n1=feutil('getnode proid2',mo1);
  %d_rail('MeshRailDist')
 end
elseif comstr(Cam,'unis');
 %% #MeshUniS : load uniaxial mesh test (from sdtweb t_ident secmodtest)
 %     [mo1,RO]=dfr_ident('MatSimo',mo1,RO); %get mat properties set dt

 fname=d_rail('wd','UniS_sector.mat');%fname=d_rail('wd','mat/23_HR/UniS_sector.mat');
 load(fname,'mo1')

 mo1.Stack{end}.NLdata.f=[20;1000];
 mo1.Stack{end}.NLdata.g=[.1;.1];
 dbstack
 out=mo1;
 
elseif nargin==3&&isfield(varargin{3},'nmap') 
 %% #MeshDOE 2022 DOE call from d_mesh
 %mo1=rail19('load',CAM); out=mo1;
 if ~isempty(evt);
 elseif isfield(varargin{3},'RangeEvt');evt=varargin{3}.RangeEvt;
 else;evt=[];
 end
 if nargin>2&&~isfield(evt,'projM')&&isfield(varargin{3},'nmap');
     evt.projM=varargin{3}.nmap;
 end
 RM=railu.nameToMeshRO(CAM,evt);
 out=d_rail('Mesh',RM); % sdtweb d_rail meshlist
 % if ishandle(2)
 %   try % Set feplot(2).nmap to experiment
 %    c2=get(2,'userdata');c2.data.nmap=struct('nmap',evt.projM);
 %    r3=evalin('caller','RO.RangeEvt');r4=nmap('CurDoLi'); 
 %    if isequal(r3,r4.RangeEvt);nmap('CurName')=r4.name{1};
 %    else;nmap('CurName')=r3.CurName;
 %    end
 %   end
 % end
elseif comstr(Cam,'beammass') 
 %% #BeamMass (was Pinault) -2

[model,RO]=railu.Mesh(varargin{:});
if isfield(RO,'fix');
    sdtw('_ewt','should be in railu.Case')
    model=fe_case(model,RO.fix{:});
end

if ~RO.cyc; RO.preCase={'rep'};
else; RO.preCase{end+1,1}='fe_cyclic(build -1 .6 0 0)';
end
model=railu.Case('case',model,RO);
if ~RO.cyc&&RO.ncell(1)>0
 if RO.half==3
  %% #Ballast_beam_random properties -4
  %mt=fe_case(mt,'fixdof','ends',sprintf('x==-.3|x==%g',.6*RO.ncell+.3));
  mt=fe_case(mt,'remove','ends'); % No ends to allow base mode
  mt=fe_case(mt,'fixdof','ends',sprintf('x==-.3|x==%g -DOF1',.6*RO.ncell+.3));
  C1=fe_mknl('init',mo1);
  i1=feutil('findelt matid 400',mt);
  if isempty(i1);error('Missing ballast');end
  pro=struct('type','p_beam','il',feutil('getil 400',mo1), ...
      'integ',C1.GroupInfo{1,3}, ...
      'constit',repmat(C1.GroupInfo{1,4},1,length(i1)));
  i1=pro.constit(1,:);coef=(1+(rand(size(i1))-.5)*RO.rand);
  
  pro.constit(1,:)=pro.constit(1,:).*coef;
  mt.il(mt.il(:,1)==400,:)=[];mt=stack_set(mt,'pro','RandomBallast',pro);
  [EGroup,nGroup]=getegroup(mt.Elt);% remove duplicate celas
  jGroup=3; cEGI= EGroup(jGroup)+1:EGroup(jGroup+1)-1;
  elt=unique(mt.Elt(cEGI,:),'rows');mt.Elt(cEGI(1:size(elt,1)),:)=elt;
  mt.Elt(cEGI(size(elt,1)+1:end),:)=[];
  sdtkey('cvsnum>1.238;','p_solid');
  r2=0:.6:3+1e-8; % Add input and output
  for j1=1:length(r2); 
   try; r2(j1)=feutil(sprintf('findnode %g 0 0',.6*fix(RO.ncell/2)+r2(j1)),mt);end
  end
  r2(rem(r2,1)~=0)=[];
  mt=fe_case(mt,'DofLoad','In',struct('def',1,'DOF',r2(1)+.03), ...
      'SensDof','Out',r2(:)+.03);
  mt=stack_set(mt,'info','Freq',logspace(log10(3),log10(500),200)');
  mt.name=sprintf('BeamBallast_rand%.2f',RO.rand);
 elseif ~RO.rand % No random
 else
 %% #Random spring ballast -4
  i1=feutil('findelt eltnamecelas',mt);i1=i1(mt.Elt(i1,7)==RO.kb);
  
  %mt.doRand=@(mt)mt.Elt.*(1+sparse(i1,7,(rand(size(i1))-.5)*RO.rand,size(mt.Elt,1),size(mt.Elt,2)));
  diag(sparse((1+(rand(size(mt.irand))-.5)*.3)))*mt.Elt(mt.irand,7);

  coef=(1+(rand(size(i1))-.5)*RO.rand);
  mt.Elt(i1,7:end)=diag(sparse(coef))*mt.Elt(i1,7:end);
  mt.irand=i1;
 end
 if RO.randp
 %% #Random pad -4
  i1=feutil('findelt eltnamecelas',mt);i1=i1(mt.Elt(i1,7)==RO.kp);  
  coef=(1+(rand(size(i1))-.5)*RO.randp);
  mt.Elt(i1,7:end)=diag(sparse(coef))*mt.Elt(i1,7:end);
 end
 if isfield(RO,'randm')&&RO.randm
 %% #Random mass -4
  i1=feutil('findelt eltnamecelas',mt);i1=i1(mt.Elt(i1,7)==RO.km);
  coef=(1+(rand(size(i1))-.5)*RO.randm);
  mt.Elt(i1,7:end)=diag(sparse(coef))*mt.Elt(i1,7:end);
 end

 if isfield(RO,'fix');mt=fe_case(mt,RO.fix{:});end
 if RO.Ftr
     if RO.half
        error('HalfTrack and FTR are not compatible options.') 
     end
  mt=feutil('joinall',mt);
  %mt=fe_case(mt,'fixdof','2DRail','matid301&x~=0 -DOF 1 2 4 6');
  mt=fe_case(mt,'remove','2DRail','remove','ends');
  mt=fn_cosim('convFtr',mt);
  %mt.Elt(feutil('findelteltname celas',mt),9)=0;% No damping
  %mt.Node(:,5)=mt.Node(:,5)-1;
 end
  model=mt; % mt
end

out=model; % ms (slice)
else
   error('Mesh%s',CAM);
end
elseif comstr(Cam,'nl');[CAM,Cam]=comstr(CAM,3);
%% #NL DOE commands to define non-linearities 
model=varargin{carg};carg=carg+1;
RO=varargin{carg};carg=carg+1;
if strcmpi(RO.NL,'pada')
  %% #NL.PadA first attempt at hyperelastic material
  % Zhuravlev table 2.3 page 48 : {Yeoh,C10 2.5264, C20 -0.9177, C30 0.4711, g1 0.5688, tau 2.635}
  %  W=\sum_{p=1}^3 C_p (I-3)^p 
  sdtw('_ewt','implement NL:padA')
  %[st,r2]=sdtm.urnPar(RO.CaseVal,'{}{pro%s,mat%s,kappa%ug,v%s}');
  %model.pl=[ 1 fe_mat('m_elastic','SI',1) 6e6 .4999 1500]; % dd iso
  model.pl=[ 1 fe_mat('m_elastic','SI',1) 6e6 .49925 1500]; % dd iso *500 larger
  dd=feutil('getdd',[1 1 3 1],model);dd.ci_ts_egt=[1 5 9 8 7 4]';
  dd.iso=[ones(3) zeros(3);zeros(3,6)]*(ones(9,1)\reshape(dd.dd(1:3,1:3),[],1));
  dd.dev=dd.dd-dd.iso; dd.obs=[dd.iso(3,:);dd.dev(3,:)];
  model.info.dd=dd;% model.info.dd.iso./model.info.dd.dev

 model=stack_set(model,'info','oProp',mklserv_utils('oprop','RealNonSym'));
 % model=stack_set(model,'info','oProp',{'method','ldl'});
 %   [st,r2]=sdtm.urnPar(RO.mat,'{}{pro%s,mat%s,kappa%ug,NL%ug}');
 model.unit='SI';
  if any(strcmpi(RO.CaseVal,'vb')); 
   %% PadA{vb}  use UP formulation 
   model.il=p_solid('dbval 1 d3 20002');
   NLdata=struct('type','nl_inout', ...
     'opt',[0,0,0], ...
     'MexCb',{{m_hyper('@hyper_g'),struct}},'adofi',-.99*ones(29,1));
   model=feutil('setpro 1 isop100',model,'NLdata',NLdata);
  end

  % sdtweb d_mesh MatHyUp
  out=model;
 
else
   error('NL%s',CAM);
end
elseif comstr(Cam,'view');[CAM,Cam]=comstr(CAM,5);
%% #View commands
if comstr(Cam,'wheelctca')
%% #ViewWheelCtcA : wheel contact A 
 cf=get(2,'userdata');
 cf.sel={'withnode {proid 3}& proid8','colordataEnerK'};
 iimouse('view',cf.ga,[ -170.4 -6.865 -460.1 -170.4 -6.865 88.78 0.00 -1.00 0.00 9.79]);
elseif comstr(Cam,'railgz')
 cf.sel={'proid~=1 8 & eltname~=celas','showfiCevalz'};
 i1=intersect(feutil('findnode proid3',cf.mdl),cf.sel.Node);
 cf.SelF{1}.fvcs=sprintf('r1=r1(:,3)-r1(%i,3);',find(i1(1)==cf.sel.Node));
 fecom colorscaleinstanttight

elseif comstr(Cam,'railarrow')
 %% #viewRailArrowA % from fe_time iterNewton rail19('viewrailArrowA');
 if evalin('caller','~exist(''dq'',''var'')')
  d1=evalin('caller','struct(''def'',Case.T*[u r],''DOF'',Case.mDOF,''data'',[norm(u(:),''inf'');norm(r(:),''inf'')])');
 elseif evalin('caller','exist(''v'',''var'')')
  d1=evalin('caller','struct(''def'',Case.T*[u r dq v],''DOF'',Case.mDOF,''data'',[norm(u(:),''inf'');norm(r(:),''inf'');norm(dq(:),''inf'');norm(v(:),''inf'')])');
 else
  d1=evalin('caller','struct(''def'',Case.T*[u r dq],''DOF'',Case.mDOF,''data'',[norm(u(:),''inf'');norm(r(:),''inf'');norm(dq(:),''inf'')])');
 end
 cf=feplot;
 if Cam(end)=='a';
   st1='proid 2 3';if ~strcmpi(st1,cf.sel.selelt);cf.sel=st1;fecom('undefline');end
 end
 cf.def=d1;
 assignin('caller','cf',cf);fecom(cf,'animfreq');
 
elseif comstr(Cam,'defx1')
 %% #viewDefX1 % from fe_time iterNewton rail19('viewDefX1');
 % allow amplification of directions other than x 

 cf=feplot; 
 cna=cf.SelF{1}.cna; if isempty(cna); return;else; cna=cna{1};end
 if isnumeric(cna)
  cf.SelF{1}.cna{1}=@(def,coef)reshape(reshape(cna*double(def),[],3)*diag([1./coef 1 1]),[],1);
  feplot;
 end   
 
elseif comstr(Cam,'railctca')
%% #ViewRailCtcA : Rail contact A : stress in initial top section 
 % cf.def=fe_def('subdef',cf.def,'end');t_exp19('viewRailCtcA')
 if carg<=nargin; model=varargin{carg};carg=carg+1;else;model=[];end
 cf=sdth.urn('feplot(2)');if isempty(cf.mdl.Elt);cf.model=model;end
 %cf.sel={' proid7 &innode {x>-259 & z >83 & x<200}','colordataEnerK'};
 %cf.sel={' proid7 &withnode {x>-259 & z >83 & x<200 & y>-9}','colordataEnerK'};
 
 cf.sel={' proid7 &withnode {x>-170 & z >73 & x<-140 & y>-9.3 & y<23.3}','colordataStress -comp3'};
 fecom('colorbar',d_imw('get','CbTR','String','\sigma_{zz} kPa'));
 if 1==2
  cf.sel={' proid7 &withnode {x>-170 & z >73 & x<-140 & y>-9.3 & y<23.3}','colordataStress mises'};
  cf.os_('CbTR_Mises');%d_imw('get','CbTR','String','z (mu)'))     
 %     'FiMat', {'@PlotInfo',{'colordataMat-edgealpha.1-alpha1','','Set o1 def0',''}}
 end
 
 fecom('colormap parula(5)')
 r1=findall(2,'type','ColorBar');if length(r1)>1; delete(r1(2:end));end
 g=r1(1);
 set(g,'units','normalized','position',[.7 .5 .04 .4])
 
 fecom colorscaleinstanttight
 
 iimouse('view',cf.ga,[ -328.2 -220.7 241.7 -155 5 77.38 0.30 0.40 0.87 7.80]);
 
elseif comstr(Cam,'railctc')
%% #ViewRailCtc [BC...] : z disp of top rail surface
%  ctcC contact surfaces
 if carg<=nargin; model=varargin{carg};carg=carg+1;else;model=[];end
 if carg<=nargin; d2=varargin{carg};carg=carg+1;else;d2=[];end

cf=sdth.urn('feplot(2)');if isa(model,'sdth');cf=model;model=[];end
if ~isempty(cf.mdl.Elt);elseif ~isempty(model);cf.model=model;
else; error('do first :  cf=feplot(2);cf.model=mo1');end
if isempty(comgui('iminfo',cf))
  t_exp19('reset');cingui('plotwd',cf,'@OsDic(SDT Root)',{'ImToFigN','ImSw50','WrW49c'});  
end
 if ~isempty(strfind(Cam,'-woff'))
  %% attempt at correcting vertical wheel offset 
   i1=feutil('findnode proid 1',cf.mdl);
   i2=feutil('findnode proid 8',cf.mdl);
   i3=fe_c(d2.DOF,[i1;i2]+.03,'ind');
   d2.def(i3,:)=d2.def(i3,:)-mean(d2.def(fe_c(d2.DOF,i1,'ind'),1));
 end
st2='colordataEvalZ-edgealpha.1';st3=';colorscaleinstanttight';
st4='';

sdtroot('SetOsDic',{'FiTimeCEnd', ...
     {'@PlotInfo',{'colorscaleinstanttight','';'chend',''}}});
   
sdtroot('SetOsDic',{'FiCtcE', ...
     {'@ColorBar',{'units','normalized','position',[0.7 0.5 0.04 0.4], ...
     'YAxisLocation','left','FontSize',12,'TickLabelsMode','auto', ...
     '@xlabel',{'String',' w (mm)','FontSize',[14]}}, ...
       '@PlotInfo',{'colorscaleinstanttight','';'coloralpha',''}}});
sdtroot('SetOsDic',{'FiCtcENoAlpha', ...
     {'@ColorBar',{'units','normalized','position',[0.7 0.5 0.04 0.4], ...
     'YAxisLocation','left','FontSize',12,'TickLabelsMode','auto', ...
     '@xlabel',{'String',' w (mm)','FontSize',[14]}}, ...
       '@PlotInfo',{'colorscaleinstanttight','';'coloralphaoff','';
         'coloredgealpha.1-alpha.1',''}}});

if comstr(Cam,'railctcb')
 % #CtcB : just top of rail -3
 st='proid7 & selface & innode {z>81 & x > -270 & x < 600}';
elseif comstr(Cam,'railctcc')
 %% CtcC top rail and bottom wheel -3 
    % rail19('viewRailCtcC -woff',cf,d1);
 st='proid 2 3';st4='FiCtcENoAlpha';
 
elseif comstr(Cam,'railctcd')
 % rail19('ViewRailCtcD')% cut along the wheel
 % rail19('viewRailCtcD -woff',cf,d1);
 st='proid 7 8 & innode {x>-167 & x<-150 & z<100}';st4='FiCtcE';
elseif comstr(Cam,'railctce')% CtcE the wheel
 st='proid 7 8 & innode{y<30}';st4='FiCtcE';
elseif comstr(Cam,'railctcf')
 %% #ViewCtcF t_exp19('viewRailCtcF',model,d3) : edge
 st='seledge';st4='FiCtcE';
 
elseif comstr(Cam,'railctcg')
 %% #ViewCtcG rail19('viewRailCtcg',model,d3) : edge+surface
 % rail19('viewRailCtcg')
 if isfield(model,'def');cf.def=model;model=[];end
 if isempty(model);model=cf.mdl.GetData;end
 mo1=model;
 if contains(Cam,'nowheel')
  mo1.Elt=feutil('selelt matid ~=1 3 8 & seledge',model);
  mo1=feutil('addelt',mo1,feutil('selelt proid 2',model));
 else
  mo1.Elt=feutil('selelt seledge',model);
  mo1=feutil('addelt',mo1,feutil('selelt proid 2 3',model));
 end
 sel=feutil('getpatch new',mo1);
 cf.SelF{1}=sel;st='';st4='';
 cla(cf.ga);fecom(cf,'colorbarOff');fecom('colordataEvalZ-edgealpha.1');
 if sdtkey('cvsnum','feplot')>1.527
  cf.SelF{1}.ColorDataInit={{@rail19,'ViewRailCtcG-x1'},sdtdef};
  d1=cf.def; 
  if isempty(d1)||~isfield(d1,'data');
  elseif d1.data(2,1)<1e-4;cf.DefF{1}.data(:,1)=d1.data(:,1)*1000;
  end
 end
  
else; st='';
end
% cf.SelF{1}.fvcs='r1=r1(:,3)/norm(r1(:,3),''inf'');'
try; if ~isempty(st)&&isequal(cf.sel.selelt,st);st='';end;end
if ~isempty(st);cf.sel={st,st2};end
if ~isempty(d2);cf.def=d2; cf.os_('FiTimeCEnd');end
if contains(Cam,'x1');  % rail19('viewRailCtcf -x1 -time10');
    rail19('viewDefX1');
    fecom colorscaleinstanttight
end
if any(Cam=='{')
 [~,RA]=sdtm.urnPar(CAM,'{}{x%g,time%g}');
 if isfield(RA,'time');fecom(sprintf('animtime%i',RA.time));end%rail19('viewRailCtcf -x1 -time10');
end
cf.os_(st4);

elseif comstr(Cam,'viewminm')
 %% #ViewMinM
 cf=feplot;
 mo2=cf.mdl.GetData;
 [mo2,C2]=fe_case(mo2,'assemble -matdes 20 1 NoT -SE');
 r=diag(mo2.K{1});%r=r/r(1);%figure(1);semilogy(sort(r))
 r=-log10(abs(r));figure(1);plot(sort(r))
 i2=fe_c(mo2.DOF,.03,'ind');
 cf.def=struct('def',r(i2),'DOF',mo2.DOF(i2));
 cf.sel='reset';fecom('showfiCEvalz');
 set(cf.ga,'clim',[3.5 4],'alim',[3.5 4]);fecom coloralpha
 fecom('colorbaron');
 
elseif comstr(Cam,'esttime');
 %% #ViewEstTime
 
 RO=varargin{carg};carg=carg+1;
 RO.test=(36-31)/100;
 % fprintf('Estimated total time %s (h:m)\n',datestr(50e-3/8e-7*/3600/24,'HH:MM'))
 % fprintf('Estimated total time %s (h:m)\n',datestr(50e-3/1e-7*.12/3600/24,'HH:MM'))

 fprintf('Estimated total time %s (h:m) for 50 ms\n',datestr(50e-3/RO.dt*RO.tstep/3600/24,'HH:MM'))

elseif comstr(Cam,'cs');
 %% #ViewCs : extract information about plastified elements

 d2=varargin{carg};carg=carg+1;
 r2=varargin{carg};carg=carg+1;
 model=r2.model; NL=model.NL{2,3};
 ind=feutil('findelt proid 17',model);
 C1=fe_def('subdofind',d2.FNL,sprintf('%i+(1:%i)',NL.iopt(1),NL.iopt(5)*NL.iopt(4)));
 C1=struct('X',{{(1:6)',(1:8)',ind,[d2.FNL.data]}}, ...
    'Xlab',{{'comp','gauss','eltind','time'}}, ...
    'Y',reshape(C1.def,6,8,length(ind),size(d2.FNL.def,2)));
 a=squeeze(any(squeeze(any(C1.Y~=0,1)),1));
 ie=find(any(a,2));it=find(any(a,1));{it,ie}

 % Display the elements with a certain plasticity

 if nargout==0
  cf=feplot;if ~isequal(cf.mdl.Elt,model.Elt);cf.model=r2.model;end
  cf.sel(1)='proid 2';
  cf.sel(2)=['eltind' sprintf('%i ',C1.X{3}(ie))];
  cf.o(1)='sel 1 def 0 '; % mesh
  cf.o(2)='sel 2 def 0 '; % mesh
 end
 out=C1; 
 if 1==2
  squeeze(reshape(C1.Y(:,:,ie,it(1)),6*8,[]))
  ie=[];
  nnz(squeeze(C1.Y(:,1,:,:,:)))
 end
elseif comstr(Cam,'pad')
%% #ViewPad{} : display min vertical motion
 
[~,RO]=sdtm.urnPar(CAM,'{x%g}{jpar%g,tmin%g}');
if ~isfield(RO,'tmin')||isempty(RO.tmin);RO.tmin=.05;end
nmap=evalin('base','RT.nmap');
C4=nmap('RangeMacro');
if ~isfield(RO,'x')||isempty(RO.x);RO.x=[-300 300 900];end
st=cellfun(@(x)sprintf('Pad%i',x),num2cell(RO.x),'uni',0);
it=C4.X{1}>RO.tmin; 
gf=1;figure(gf);clf;
for j2=1:size(C4.Y,3)
for j1=1:length(st)
 i1=find(sdtm.regContains(C4.X{2}(:,1),st{j1}));
 r2=vhandle.cdm.urnVec(C4,sprintf('{y,l%i}{y,l%i}{cp}',i1(2),i1(1)));
 h=plot(C4.Y(it,i1(2),j2),C4.Y(it,i1(1),j2),'DisplayName',[C4.X{3}{j2}]); 
 xlabel(regexprep(r2.Xlab{1},'[-\d]',''))
 try;ylabel(regexprep(r2.X{2}{1},'[-\d]',''));end
 hold on
end
end
hold off
legend('location','best','interpreter','none')
cingui('plotwd',gf,'@OsDic(SDT Root)',{'ImToFigN','ImSw80','WrW49c'});
grid on; axis tight; 

%{y,l1}

elseif comstr(Cam,'dz')
%% #ViewDz : display min vertical motion
%rail19('viewdz',model,d1);
if carg>nargin; cf=feplot; mo1=cf.mdl; d1=cf.def;
else
 mo1=varargin{carg};carg=carg+1;
 d1=varargin{carg};carg=carg+1;
end
if comstr(Cam,'gap')
 i1=feutil('findnode proid2',mo1);
 i2=feutil('findnode proid3',mo1);
 figure(1);
 plot(-d1.data(:,4),min(fe_c(d1.DOF,i1+.03)*d1.def)-min(fe_c(d1.DOF,i2+.03)*d1.def));
elseif comstr(Cam,'dzrail')
 %% #ViewDzRail : display map 
 n1=feutil('getnode proid2',mo1);
 [n2,i2]=sortrows(round(n1*100),[5 6]);n1=n1(i2,:);
 i1=reshape(n1(:,1),length(unique(n2(:,6))),[])';
 r1=reshape(n1(:,5),size(i1,2),[])';
 r2=reshape(n1(:,6),size(i1,2),[]);
 C1=struct('X',{{d1.data*1000,r1(:,1),r2(:,1)}},'Xlab',{{{'Time','ms',[]},{'x','mm',[]},'y'}}, ...
     'Y',reshape((fe_c(d1.DOF,i1(:)+.03)*d1.def)',size(d1.def,2),size(r1,1),[]));
 C1.name='DzRail';C1.Ylab='Dz'; 
 C1.PlotInfo=ii_plp('plotinfo2D -type surface',C1); 
 C1=sdsetprop(C1,'PlotInfo','ua.YFcn','r3=-r3;');
 ci=iiplot(13,';');
 cingui('plotwd',ci,'@OsDic(SDT Root)',{'ImToFigN','ImSw80','WrW49c'});
 iicom('curveinit',C1);ci.osd_('CbTR{string,-z}','CmParulaB');iiplot(ci);
 
end
out=ci;

elseif comstr(Cam,'fz');[CAM,Cam]=comstr(CAM,3);
%% #ViewFz : display the vertical force

% 12e3*9.81*1e3*1e-6
if carg<=nargin; d2=varargin{carg};carg=carg+1;
else; cf=feplot;d2=cf.def;
end
if carg<=nargin&&isfield(varargin{carg},'Elt');mo1=varargin{carg};carg=carg+1;
end
% extract vertical resultant from FNL (not from K)
if ~isfield(d2.FNL,'data');d2.FNL.data=0;end
i3=find(strcmpi(d2.FNL.NL(:,2),'Contact'));NL=d2.FNL.NL{i3,3}; %#ok<FNDSB> 
NL.iNL=reshape(NL.iNL,[],length(NL.wjdet));
C2=struct('X',{{d2.FNL.data*diag([1000 1e-6 1 1]), ...
    {'Fx','kN';'Fy','kN';'Fz','kN';'Sc','mm^2'}}}, ...
    'Xlab',{{{'Time','ms',[];'Force','kN',[];'X','mm',[]},'Comp'}}, ...
    'Y',reshape(d2.FNL.def(NL.iNL,:),3,[],size(d2.FNL.def,2)),'Ylab',{{'Load','kN'}});
if ~isfield(d2,'name');C2.name='Forces (Fz target 117.72)';
else; C2.name=d2.name;
end
j1=strcmpi(d2.FNL.NL(:,2),'Contact');

 %out.data(:,2)=(NL.wjdet(:)'*out.FNL.def(NL.iNL(3,:),:))'; 

r3=NL.wjdet'*double(squeeze(C2.Y(3,:,:))~=0);% surface
r2=ones(size(NL.wjdet))'/1e6; % kN
C2.Y=reshape(r2*reshape(permute(C2.Y,[2 1 3]),size(C2.Y,2),[]),3,[])';
C2.Y(:,4)=r3;C2.X{2}(4,1:2)={'Surf','mm^2'};
[CAM,Cam,v]=comstr('v',[-25 2],CAM,Cam);
if comstr(Cam,'x');dbstack; keyboard;end
i1=~isfinite(C2.X{1}(:,2));C2.Y(i1,:)=[];C2.X{1}(i1,:)=[];
if isfield(d2,'info')
  C2.info=d2.info;
  if isfield(C2.info,'name');C2.name=C2.info.name;end
  if isfield(d2.info,'xgap')&&~isempty(d2.info.xgap)
   % Display band for gap
   try
   r2=interp1(C2.X{1}(:,3),C2.X{1}(:,1),d2.info.xgap);
   if all(isfinite(r2))
    C2.ID={struct('po',[r2],'marker','band', ...
        'tooltip',sprintf('gap %.1f %.1f',d2.info.xgap))};
    %c3.Stack{c3.ua.sList{1}}.ID=struct('po',c3.Stack{c3.ua.sList{1}}.info.xgap(2:end,:),'marker','band')
    % ii_plp(struct('po',C3.info.xgap(2:end,:),'marker','band'))
   end
   end
  end
end
if size(d2.data,2)>3
 coef=-208e8*1e-6; if isfield(d2.info,'Kpad');coef=-d2.info.Kpad(3);end
 C2.Y(:,end+(1:size(d2.data,2)-3))=coef*d2.data(:,4:end);
 C2.X{2}(end+(1:size(d2.data,2)-3),1)=cellfun(@(x)sprintf('Pad%i',x),num2cell(1:size(d2.data,2)-3),'uni',0);
end

if nargout>0;out=C2;
elseif size(C2.Y,1)<4; fprintf('Fx Fy Fz\n');disp(C2.Y);
elseif comstr(Cam,'fft')
  %% rail19('ViewFz fft -fmax 2000 tmin 52',d1);
  C2=ii_mmif([Cam  '-struct'],C2);
  c4=iiplot(4,';');iicom('curveinit','Fz',C2);
  cingui('plotwd',c4,'@OsDic(SDT Root)',{'ImToFigN','ImSw50','WrW99c'});
  iicom(c4,'ch',{'Load','Fz'});
  iicom('sub 1 1 1');
   
else
 ci=iiplot(3,';'); cingui('plotwd',ci,'@OsDic(SDT Root)',{'ImToFigN','ImSw50','WrW99c'});
 C2.PlotInfo={'sub 1 1 1 1 3','';'ua.axProp',{'@EndFcn',rail19('@trajText')}};
 iicom('curveinit',C2.name,C2);
% if size(ci.ax,1)~=1; iicom(ci,'sub 1 1 1  1 3');end
% ci.ua.axProp={'@EndFcn',rail19('@trajText')};
 iicom('chall');
end
 
% r1=[-170 -7.5 7.5]

elseif comstr(Cam,'def')
%% #ViewDef : do step and add trajectory
def=varargin{carg};carg=carg+1;
RO=varargin{carg};carg=carg+1;
def=fe_def('subdef',def,sprintf('nstep%i',RO.nstep));
i1=fe_c(def.DOF,feutil('findnode proid 1 8',RO.mdl)+.01,'ind');
def.def(i1,:)=def.def(i1,:)+RO.v*repmat(def.data(:,1)',length(i1),1);
out=def;

elseif comstr(Cam,'raild1')
%% #ViewRailD1

cf=feplot(3);d1=varargin{carg};carg=carg+1;

cf.sel={'proid 7 & withnode {x<50 & x>-370}'};fecom showficevalz
d2=d1;
d2.data(:,3)=of_time('lininterp',d1.FNL.NL{1,3}.table(:,1:2),d2.data(:,1),zeros(1,3))-175;
d2.LabFcn='sprintf(''t=%.0f ms x=%.1f mm F=%.2f kN'',def.data(ch,[1 3 2]).*[1000 1 1e-6])';

model=cf.mdl.GetData;
%r2=min(fe_c(d1.DOF,feutil('findnode proid8',model)+.03)*d1.def);
r2=(fe_c(d1.DOF,49343+.03)*d1.def);
d2.def=d2.def-ones(size(d2.def,1),1)*r2;

cf.def=d2; fecom('chend');
fecom colorscaleinstanttight;cf.os_('CmParulaB');



elseif comstr(Cam,'fcxmax')
%% #ViewFcxmax : extract max along x
% rail19('viewFcxmax')
cg=feplot(10); 
mo1=cg.mdl.GetData;d1=cg.def; 
if isempty(mo1.Node); rail19('ViewFcField');mo1=cg.mdl.GetData;d1=cg.def; end

[r1,i1]=min(mo1.Node(:,5:6)*[1;1]);i1=mo1.Node(i1,1);
i1=feutil('geolinetopo',mo1,struct('starts',i1,'dir',[0 1 0]));
i1=feutil('geolinetopo',mo1,struct('starts',i1{1},'dir',[1 0 0]));
i1=horzcat(i1{:}); % Contact surface topology
i1(:,~any(ismember(i1,fix(d1.DOF))))=[];
i1(~any(ismember(i1,fix(d1.DOF)),2),:)=[];
d1=feutilb('placeindof',i1(:)+.03,d1);
r2=squeeze(max(reshape(d1.def,size(i1,1),size(i1,2),[]),[],2));

C1=struct('X',{{mo1.Node(i1(:,1),5),d1.data(:,1)*1000}}, ...
    'Xlab',{{'x',{'Time','ms',[]}}}, ...
    'Y',r2); C1.DimPos=[2 1];
C1.Ylab={'Pressure','MPa'};
C1.PlotInfo=ii_plp('PlotInfo2D -type "surface"',C1);
C1=sdsetprop(C1,'PlotInfo','ua.YFcn','r3=abs(r3);');
ci=iiplot;iicom(ci,'curveinit','FcXMax',C1);
ci.osd_('CbTR{string,MPa}');

elseif comstr(Cam,'fcfield')
%% #ViewFcField : display contact field for dianostic
 
if carg>nargin; cf=get(2,'userdata'); d1=cf.def;
else;d1=varargin{carg};carg=carg+1;
end

r2=d1.FNL;
NL=r2.NL{end};n1=NL.GaussCoor; 
w=repmat(NL.wjdet',3,1);w=diag(sparse([1./w(:);0]));
r2.def=w*r2.def*1e-3; % go to MPa from milli-N/mm^2 
r2=fe_def('subdofind',r2,any(r2.def,2)); 

n1(:,1)=n1(:,1);
mo1=fe_fmesh('delaunay',n1);mo1.Elt=feutilb('t32q4',mo1);

cg=feplot(10);cg.model=mo1; cg.sel='withnode {x>-20 & x<20 &y>-10 & y<15}';
rail19('reset');cingui('plotwd',cg,'@OsDic(SDT Root)',{'ImToFigN','ImSw50','CrAll','WrW49c'});  
fecom showficevalz;

i2=sparse([51 52 50],1,[1 2 3]); 
r2.DOF=fix(r2.DOF)+i2(round(rem(r2.DOF,1)*100))/100; r2.fun=[0 4];
r2.data=d1.data; 
r2.data(:,3)=of_time('lininterp',d1.FNL.NL{1,3}.table(:,1:2),r2.data(:,1),zeros(1,3))-175;

r2.LabFcn='sprintf(''t=%.1f ms x=%.1f mm F=%.2f kN'',def.data(ch,[1 3 2]).*[1000 1 1e-6])';
cg.def=r2; fecom('chend');

r3=r2.def(:,min(80,size(r2.def,2))); [fe_c(r2.DOF(r3~=0)) num2cell(r3(r3~=0))];ans(1:20,:)
fecom colorscaleinstanttight
cg.os_('CmParulaB');cg.os_('CbTRNoLab');
r1=get(cg.ga,'colormap');r1(end,:)=1; set(cg.ga,'colormap',r1);
cg.SelF{1}.fvcs='r1=-r1(:,3);';feplot(cg);
 
%iimouse('view',gca,[ -0.3938 4.503 397.2 -0.3938 4.503 83.89 0.00 1.00 0.00 9.26]);
%iimouse('view',gca,[ -0.38 -0.1919 345.8 -0.38 -0.1919 84.15 0.00 1.00 0.00 8.17]);
iimouse('view',gca,[ 0.3539 2.522 332.1 0.3539 2.522 85.72 0.00 1.00 0.00 9.77]);
axis on

% i2=unique(fix(r2.DOF(any(r2.def(:,100:end-50),2))));
% figure(1);clf; plot(n1(i2,1),n1(i2,2),'+'); axis equal
% fecom('imwrite',struct('PlotWd',{{'@OsDic',{'FnI','ImMovie'}}}));

elseif comstr(Cam,'freqdef');[CAM,Cam]=comstr(CAM,8);
%% #ViewFreqDef : compute spectrum and display with shapes too

  cf=feplot(2,';');d1=varargin{carg};carg=carg+1; 
  d2=ii_mmif(['fft -struct' CAM],fe_def('subdof',d1,cf.sel.Node));
  d2=fe_def('subch curve',d2,{'DOF',find(any(d2.Y))});
  
  [r1,i1]=sort(mean(abs(d2.Y))); d2=fe_def('subch curve',d2,{'DOF',i1});
  c4=iiplot(4);iicom(c4,'curveinit','Def',d2);
  cf.def=struct('def',d2.Y.','DOF',d2.X{2},'data',d2.X{1}, ...
      'LabFcn','sprintf(''%i at %.4g Hz'',ch,def.data(ch))');
elseif comstr(Cam,'freq{');
 %% #ViewFreq{ renew frequency analysis 

 [~,RF]=sdtm.urnPar(CAM,'{}{tmin%g,spectro%ug}');
 if ~isfield(RF,'tmin')||isempty(RF.tmin);RF.tmin=[];
 else; RF.tmin=['tmin' sprintf(' %g',RF.tmin)];
 end



 if isfield(RF,'spectro')% rail19('viewFreq{spectro.02,tmin.05}');
  c21=sdth.urn('iiplot(3).Clone{21}');
  c3=get(3,'userdata');
  if carg<=nargin; C3=varargin{carg};carg=carg+1;
  else; C3=c3.Stack{c3.ua.sList{1}};
  end
  st=sprintf('spectro BufTime %g Overlap .95 fmin 200 2500 -window hanning %s',RF.spectro,RF.tmin);
  spec=ii_signal(st,C3);
  C2=spec.GetData; 
  C2.X{1}=[interp1(C3.X{1}(:,1),C3.X{1}(:,2),C2.X{1}) C2.X{1}];
  C2.Xlab{1}={'WheelPos','mm',[];'Time','s',[]};
  iicom(c21,'curveinit',C2)
  c21.os_('CbTR');iicom('ylin');

 elseif sdtm.Contains(CAM,'def') % rail19('viewFreq{def}') 
   cf=feplot(2,';'); nmap=cf.data.nmap.nmap;
   cf.sel='matid ~=1 3 8 & seledge';fecom showficevalz
   d4=nmap('CurTime');
   d3=ii_mmif(['fft  -fmin 1 5e3 -struct', RF.tmin],d4,struct('Out','def'));
   %d3=ii_mmif(['fft  -fmin 1 5e3 -struct', RF.tmin],d4,struct('Out','def'));
   d3.TR=fe_def('subdof',d4.TR,cf.sel.Node);
   cf.def=d3; 

 else
  c20=sdth.urn('iiplot(3).Clone{20}');
  c3=get(3,'userdata');
  if carg<=nargin; C3=varargin{carg};carg=carg+1;
  else; C3=c3.Stack{c3.ua.sList{1}};
  end
  ii_mmif(['fft -Display20 -fmin 1 5e3',RF.tmin],C3)

  iicom(c20,';sub 1 1 1 1 1;xlog')
  cingui('plotwd',3,'@OsDic(SDT Root)',{'ImGrid','ImToFigN','ImSw80','WrW49c'});
  cingui('plotwd',20,'@OsDic(SDT Root)',{'ImGrid','ImToFigN','ImSw80','WrW49c'});
 end
  % d3=ii_mmif('fft  -fmin 1 5e3 -struct',nmap('CurTime'))


elseif comstr(Cam,'stress');[CAM,Cam]=comstr(CAM,8);
%% #ViewStress : compute spectrum and display with shapes too

 RO=varargin{carg};carg=carg+1; 
 cf=feplot(2,';');d1=cf.def;
 
 mo1=fe_case(cf.mdl.GetData,'reset');
 mo1.Elt=feutil('selelt withnode',mo1,RO.at);
 cut=fe_caseg('StressCut-SelOut',struct('type','Gauss'),mo1);
 C2=fe_stress('stressMises',mo1,d1);

elseif comstr(Cam,'cz')
%% #ViewCz view wheel trajectory
 RT=varargin{carg};carg=carg+1; 
figure(10);clf % xxxAB pas figure 2 car feplot
subplot(1,2,1);
plot(RT.Cz.X{1}*1000,RT.Cz.Y(:,2)/1000,'r');%plot  the acceleration-time;
grid on
xlabel('Time (ms)'); ylabel('Acceleration (m/s^2)'); axis tight;
subplot(1,2,2); 
plot([RT.Cz.Y(:,1)'],RT.Cz.Y(:,4)/1000,'r');
legend('off')
hold on;xline(-7.5,'b');legend('speed','gap');grid on
xlabel('Displacement (mm)'); ylabel('Speed (m/s)'); axis tight;

elseif comstr(Cam,'hr');[CAM,Cam]=comstr(CAM,3);
%% #ViewHr : standard views for HR
if comstr(Cam,'full/red')
 r2=varargin{2};r3=varargin{3};carg=4;
 RB=struct;RB.Range=feutil('rmfield',r3,'Res','VectFcn','nmap','Project','level'); 
 RB.InterpFcn=sdtm.urnCb('interp1(linear,extrap)');
 C3=fe_def('curvejoin',RB,r3.Res);C3.name='Reduced';
 C3=fe_def('subchcurve',C3,{'Time',@(x)x(:,1)>.2});
 if isempty(r2); 
  C4=C3;
  RO.ch={'Comp',2;'jPar','all'};
  RO.li=sprintf('Li{L{%i-,%inone},M{%inone,%i.},C{%i}}',size(C3.Range.val,1)*ones(1,5));
 else
  C2=fe_def('curvejoin',struct('InterpFcn',{sdtm.urnCb('interp1(linear,extrap)')}),r2.Res);C2.name='Full';
  C4=fe_def('curvejoin',struct('InterpFcn',{sdtm.urnCb('interp1(linear,extrap)')}),C2,C3);
  C4.Xlab(3:4)={'A','Ty'};C4.name='Compare';
  RO.ch={'Comp',2;'Ty',1:2;'A',1:2}; RO.li='Li{L{2-,2none},M{2none,2.},C{2}}';
 end
 c12=iiplot(12,';');
 iicom('curveinit',C4);
 iicom('polar.Comp(2)');iicom('ch',RO.ch)
 d_imw(RO.li,12)
elseif comstr(Cam,'chfreq')
 r3=varargin{2},r4=varargin{3};carg=4;
 C3=fe_def('curvejoin',r3.Res);C3.name='Reduced';
 C3=fe_def('subchcurve',C3,{'Time',@(x)x(:,1)>r4(2)});
 %C4=fe_def('curvejoin',struct('InterpFcn',{sdtm.urnCb('interp1(linear,extrap)')}),C2,C3);
 %C4.Xlab(3:4)={'A','Ty'};C4.name='Compare';
 c12=iiplot(r4(1),';');
 iicom('curveinit',C3);
 iicom('polar.Comp(1)');
 iicom('ch',{'Comp',2;'Z join','all'})
 %d_imw('Li{L{2-,2none},M{2none,2.},C{2}}',np)
else;error('ViewHR%s',CAM);
end

elseif comstr(Cam,'traj');[CAM,Cam]=comstr(CAM,3);
%% #ViewTraj : view trajectory 

figure(1);subplot(121);
plot(C3.X{1}(:,1),gradient(C3.X{1}(:,3))/diff(C3.X{1}(1:2,1))/1000)
subplot(122); vhandle.cdm.urnVec(C3,'{x,1}{x,3}{gf1,tight,os{ImGrid}}');
cingui('plotwd',1,'@OsDic',{'ImLw40','WrW90c'});comgui('imwrite',1)

elseif comstr(Cam,'entry');[CAM,Cam]=comstr(CAM,6);
%% #ViewEntry
projM=d_rail('nmap');
while carg<=nargin
 tag=varargin{carg};val=[];
 if isKey(projM,tag); val=projM(tag);end
 if isempty(val);cM=projM('Map:Slice');if isKey(cM,tag);val=cM(tag);end;end
 
end
elseif comstr(Cam,'jic');
  %% #ViewJic : loop on JIC post-treatements
  [~,RO]=sdtm.urnPar(CAM,'{}{}');
  ci=iiplot(2,';');c2=ci;
  for j1=1:length(RO.Other)
   switch lower(RO.Other{j1})
   case 'fixpos'
      cf=feplot(3,';');n1=cf.CStack{'Test'}.Node+[0 0 0 0   -7.5*.6 0 0]; %shift origin
      x=round(n1(:,5)/.6*100)/100;
      if min(x)==-2&&max(x)==30.5;x=x+1;end % Robust to shift
      st1=intersect({'Test','COH','Hlog'},ci.Stack(:,2));
      for j2=1:length(st1)
       C1=ci.Stack{st1{j2}}; 
       if size(C1.Y,3)~=length(x);error('not expected');end
       C1.X{3}=x;C1.Xlab{3}={'Pos','\times 0.6m',[]};
       ci.Stack{st1{j2}}=C1;
      end
   case 'plotwd'
     gf=findobj(0,'type','figure','tag','iiplot');
     for j2=1:length(gf)
           cingui('plotwd',gf(j2),'@OsDic',{'ImToFigN','ImSw80','WrW49c','ImGrid'});
     end
 'xxx move to osM'

   otherwise 
    if strncmpi(RO.Other{j1},'recep',5)
   %% #ViewJicRecep : transform to receptance, place nodes -3
     [~,RT]=sdtm.urnPar(RO.Other{j1},'{}{fmin%ug,accRatio%ug}');
   Test=c2.Stack{'Test'};Test.Xlab{1}='Frequency [Hz]';
   Test=fe_def('subdef',Test,Test.X{1}(:,1)>RT.fmin);
   if isfield(RT,'accRatio')
    r1=RT.accRatio*max(abs(Test.Y(:)));
    Test.Y(abs(Test.Y)<r1)=NaN;
   end
   Test=fe_def('subdef',Test,Test.X{1}(:,1)>RT.fmin);
   Test=cdm.safeFreqDeriv(Test,struct('if','m/s2','to','m/N','pow',-2));
   Test.DimPos=[1 3 2];
   COH=c2.Stack{'COH'};iw=~ismember(COH.X{1},c2.Stack{'Test'}.X{1});
   COH.X{1}(iw)=[];COH.Y(iw,:,:)=[]; c2.Stack{'COH'}=COH;
   ci.Stack{'Test'}=Test;
    elseif strncmpi(RO.Other{j1},'subtime',7)
     %% #ViewJICSubTime : extract part of the train passage files -3
     % d_rail('ViewJic{SubTime{nameTrainA,day,TrainTypexxx}}')
     [~,RT]=sdtm.urnPar(RO.Other{j1},'{}{name%s,day%31,TrainType%s,ch%s,jTrain%ug}');
     st1=['Pre' RT.name]; 
     Time=c2.Stack(st1); if isempty(Time);d_rail('LoadJIC',RT.name);Time=c2.Stack(st1);end
     Time=feval(process_r('@SigEvt'),Time);

     ta=Time.Source.Range;
     if isfield(RT,'day')&&RT.day==1
      ia=ta(:,'Time')<datenum('28-may-2026 04:00'); Time(:,:,ia)=[];
     end
    if ~isempty(RT.TrainType)
     ib=ta(:,'TrainType')~=find(strcmpi(ta.param.TrainType.choices,RT.TrainType));
     Time(:,:,ib)=[];
    end
    if isfield(RT,'jTrain')&&~isempty(RT.jTrain)
     ib=~ismember(ta(:,'jTrain'),RT.jTrain);
     Time(:,:,ib)=[];
    end
    if ~isempty(RT.ch)
      ch=find(~sdtm.regContains(Time.X{2}(:,1),RT.ch));% channels to clip
      if isempty(ch)
      elseif nnz(ch)==size(Time.X{2},1); warning('%s all channels > not clipping',RT.ch)
      else
        Time(:,ch,:)=[];
      end
    end
    stack_set(c2,'curve','Time',Time);
    iicom(c2,'showd_rail.JicTimeA')

     eval(iigui({'Time','c2'},'SetInBaseC'))
    elseif strncmpi(RO.Other{j1},'demod',5)        
   %% #ViewJicDemod : estimate using demodulation  -3
     [~,RT]=sdtm.urnPar(RO.Other{j1},'{}{harm%g,jTrain%ug}');
     r2=struct;
     if isfield(RT,'jTrain'); r2=struct('jPar',RT.jTrain);end
     [Time,ta,ev2,vel]=getShown(c2,r2);
     tw=vel.X{1}(vel.Y(:,2)~=0);vw=vel.Y(vel.Y(:,2)~=0,1);
     C3=Time(:,:,ev2.jPar);C3.X{1}(:,2)=interp1(tw,vw,C3.X{1},'linear','extrap')*30;
     C3.Xlab{1}(2,1:3)={'iFreq','Hz',[]};
     projM=sdth.urn('iiplot(2).nmap.nmap');
     projM('d_squeal.ViewHBV')='HBV{}'; % ,tclip 5 3,bandpass 800 1400
     RD=struct('projM',projM,'harm',1:5,'chRef',12:19,'jPar',ev2.jPar,'ci',2, ...
         'do','{ReEstY}','f',C3.X{1}(:,2),'decimate',1, ...
         'dmBand',100,'ifBand',80,'aeBand',200, ...
         ... 'dmBand',200,'ifBand',200,'aeBand',20, ...
         'Yrem',2,'Time',C3);
     if isfield(RT,'harm');RD.harm=RT.harm(:);end
     projM('HBV')=RD;
     d_squeal('viewHbv')
     C2=projM('ParShape');C2.name=sprintf('jTrain%i',ev2.jTrain);projM('ParShape')=C2;
     stack_set(c2,'curve','ParShape',C2)
     d_squeal('viewPar{f(t,a),cuParShape}')
     c2.Stack{'TimeRem'}.name=[C3.name 'TimeRem'];
     C4=c2.Stack{'TimeRem'};C4.Y=C3.Y-C4.Y;C4.name=[C3.name 'TimeHarm'];c2.Stack{'curve','TimeHarm'}=C4;
     iicom showd_rail.JicSpecRem
     C2=projM('ParShape');X=C2.X{1};f=(0:length(X)-1)'/length(X)/diff(X(1:2,1));F=fft(X(:,2));
     figure(104);semilogy(f,abs(F));xlim([1 50])


    elseif strncmpi(RO.Other{j1},'twheel',6)        
   %% #ViewJicTWheel : wheel impulse response -3
     [Time,ta,ev2,vel]=getShown(c2);jPar=ev2.jPar;
     t=vel.X{1}(vel.Y(:,2)~=0);
     C3=Time(:,:,jPar);tw=vel.X{1}(vel.Y(:,2)~=0,1);
     C2=struct('X',{{(0:round(min(diff(t))/2/diff(Time.X{1}(1:2))))'*diff(Time.X{1}(1:2)), ...
         C3.X{2},vel.Y(vel.Y(:,2)~=0,1)}}, ...
         'Xlab',{{{'Time-T_{trig}','s',[]},'out','vWheel'}}, ...
         'Y',[],'name',sprintf('jTrain%i',ev2.jTrain),'Ylab',2); 
     for j2=1:size(C2.X{3},1)
       it=find(C3.X{1}>tw(j2),1,'first')+(0:size(C2.X{1},1)-1)-100;
       C2.Y(:,:,j2)=C3.Y(it,:);
     end
     stack_set(c2,'curve','TWheel',C2);
     c14=sdth.urn('iiplot(2).clone(14)');iicom(c14,'iixonly','TWheel');
     iicom(c14,'ch',{'vWheel','all'})
  %   figure(1);h=plot(C2.X{1},C2.Y); axis tight
      h=c14.ua.ob(1:end-1,1);cdm.lineSeq(h(1:2:end),struct('ColorGradient',[1 0 0;.5 0 0]))
      cdm.lineSeq(h(2:2:end),struct('ColorGradient',[0 0 1;0 0 .5]))
     cingui('plotwd',c14,'@OsDic(SDT Root)',{'ImToFigN','ImSw80','WrW49c'});
    elseif strncmpi(RO.Other{j1},'pspec',4)        
     %% #ViewJIC.pspec : position spectrum xxx -3
     [Time,ta,ev2,vel]=getShown(c2);jPar=ev2.jPar;
     t=vel.X{1}(vel.Y(:,2)~=0); it=vel.Y(:,2)~=0; v=vel.Y(it,1);
     C3=Time(:,:,jPar);tw=vel.X{1}(vel.Y(:,2)~=0,1);
     p=cumsum(interp1(t,v,C3.X{1},'linear','extrap'))*diff(C3.X{1}(1:2));
     C3.X{1}=p;C3.Xlab{1}={'Pos','m',[]};
     % now resample at 1 mm
     C4=C3; C4.X{1}=(0:5e-4:C3.X{1}(end,1))'; C4.Y=interp1(C3.X{1},C3.Y,C4.X{1},'linear','extrap');
     stack_set(c2,'curve','PResp',C4);c2.Stack{'PSpec'}=[];

     c14=sdth.urn('iiplot(2).clone(14)');iicom(c14,'showd_rail.JicPSpec')
     c2.Stack{'PSpec'}.Source.Xlab{2}={'Spatial frequency','1/m',[]};
     

    elseif strncmpi(RO.Other{j1},'harm',4)        
     %% #ViewJIC.Harm : d_rail('ViewJic{harm{hdof1:3,vcoef30}}') -3
     [~,RT]=sdtm.urnPar(RO.Other{j1},'{}{hdof%g,vcoef%ug}');
     [Time,ta,ev2,vel]=getShown(c2);
     if isempty(vel);fprint('No vel\n');return;end
     it=vel.Y(:,2)~=0; 
     figure(13);delete(findobj(13,'tag','vharm'))
     t=vel.X{1}(it);
     if all(t<min(get(get(13,'currentaxes'),'xlim')));
         warning('No visible wheel') 
     else
     line(t,vel.Y(it)*RT.vcoef*RT.hdof(:)','Tag','vharm', ...
         'linestyle','none','marker','+','Color','k');
     end
    elseif strncmpi(RO.Other{j1},'qg',4)        
        %% #ViewJIC.Qg : d_rail('ViewJic{qg}') principal coordinates -3
        ci=get(2,'userdata'); projM=ci.data.nmap.nmap;
        RC=projM('d_rail.ViewJic.Qg'); 
        c16=sdth.urn('iiplot(2).clone(16)');c15=sdth.urn('iiplot(2).clone(15)');
        % Keep SVD sensors
        C1=ci.Stack{'Test'};i1=~sdtm.regContains(C1.X{2}(:,1),RC.Out);
        C1.X{2}(i1,:)=[];C1.Y(:,i1,:)=[];
        % xxx flip sign of F+2Y, F+32Y 
        i3=sdtm.regContains(C1.X{2}(:,1),'^F.*Y$');C1.Y(:,i3,:)=-C1.Y(:,i3,:);

        %C2=ii_mmif('mmif -struct',C1);C2.name=['MMIF32_' C1.name];iicom(c15,'curveinit',C2)
        C1.name=[RC.Root C1.name];iicom(c15,'curveinit',C1);
        iicom(c15,'ch',{'Out',size(C1.Y,2);'Pos',52})

        %RC=struct('wtarg',[181 129 1514 887],'ptarg',51:52,'band',[120 190 2; 1510 1530 1;870 890 1]);
        C3=C1; C3.name=['Gen' C1.name];   C2=C1;j4=0;
        for j3=1:size(RC.band,1)
            %iw=find(abs(C1.X{1}-RC.wtarg(j3))/RC.wtarg(j3)<.02);  
            iw=C1.X{1}>RC.band(j3,1)&C1.X{1}<RC.band(j3,2);  
            [u,s,v]=vhandle.matrix.rsvd(reshape(permute(C2.Y(iw,:,RC.ptarg),[1 3 2]),[],size(C1.Y,2)));
            v(:,RC.band(j3,3)+1:end)=[];j4=j4(end)+(1:size(v,2));
            Y=permute(C2.Y,[2 1 3]); Z=(v'*reshape(Y,size(Y,1),[]));
            Y=Y-reshape(v*Z,size(Y));   C2.Y=permute(Y,[2 1 3]);%rest
            C3.Y(:,j4,:)=permute(reshape(Z,size(Z,1),size(C1.Y,1),[]),[2 1 3]);
            for j2=1:size(v,2);C3.X{2}{j4(j2)}=sprintf('q(v%.0f)',RC.wtarg(j4(j2)));end
            C3.v(:,j4)=v;
        end
        C2.name='Rest';iicom(c15,'curveinit',{'curve',C1.name,C1;'curve',C2.name,C2;});iicom(c15,'ch',{'Out',1:4;'Pos',52})
        set(c15.ua.ob(5:8,1),'linestyle',':')
        iicom(c16,'curveinit',C3);iicom(c16,'ch',{'Out',1:length(RC.wtarg);'Pos',52})
        asTex(vhandle.tab([{''} num2cell(RC.wtarg(1:size(C3.v,2)));C1.X{2}(:,1) num2cell(round(C3.v))]))
        cdm.annot(RC.annot)
        sdth.os(16,'p.',{'ImGrid','ImSw80','WrW49c'});

    else; error('Not implemented')
    end
   end
  end

else; error('View%s',CAM);
end  
elseif comstr(Cam,'traj')
 %% #traj : build trajectory curve ----------------------------2
[~,RT]=sdtm.urnPar(CAM,'{}{v%ug,Fn%ug,zu%ug}');
dbstack; keyboard; 

elseif comstr(Cam,'nmap');
%% #nmap list of named experiments used for demos and non-regression tests ---

[key,nmap,uo,carg]=sdtm.stdNmapArgs(varargin,CAM,carg);RO.inKeys=nmap.keys;
projM=nmap;

%% #Cin: #Map:Cin parameter formating and tooltip  ----2

%cinM=nmap('Map:Cin');
%ua=struct('ColumnName',{{'name','value','tooltip'}}, ...
%    'table',{{'root','cur','name root substring'}}); 
%cinM.add=ua;  % Create a default CinCell structures to be used for vhandle.uo 
% projM.append(d_rail('nmap'));projM('Map:Cin')

cinM=projM('Map:Cin');% Create a default CinCell structures to be used for vhandle.uo 
cinM.add=['top(-700 300#%g#"contact refine start end (rail direction)")' ...
          'topCoarse(0#31#"do not refine coarse")' ...
          'gKC( #%g#"sleeper gradient properties")' ...
          'rail( #%s#"Rail Urn, eg U60")' ...
          'pad( #%s#"Pad Urn, eg PadFuSn{io4}")' ...
          'sleeper( #%s#"Sleeper Urn, eg mass{4}")' ...
          'sub( #%s#"Sub-structure Urn, eg spring{k,c}")' ...
          'sw(.6#%s#"slice width")' ...
          'quad(#31#"use quadratic elements")' ...
          'spos(#31#"position of sleeper in slice 1=half, 0=centered ")' ...
          'unit(SI#%s#"unit system SI/TM/MM, ... ")' ...
          'Tgrad(gc#%s#"type of gradient at the end xxx/ track ends")' ...
          'InterMPC(1#31#" use MCP for non-conform refinement")' ...
     ... % #Cin.contact   -3      
          'Kc(-23e9#%ug#"contact stiffness (>0 lin,<0 sqrt)")' ...
          'delta(20#%ug#"contact lowpass")' ...
          'Fl(20#%ug#"contact saturation")' ...
     ... %
          'Lc(50#%g#"characteristic length for rail/wheel mesh")' ...
          'CLc(2#%g#"characteristic length for rail/wheel contact")' ...
          'CDiam(12#%g#"width of potential contact")' ...
          'CThick(10#%g#"thickness of contact refined zone")' ...
     ... %
          'Wref(coarse1#%s#"wheel refinement strategy")' ...
     ... %
          'dt(1e-5#%g#"time step")' ...
          'Vel(20#%ug#"train velocity m/s")' ...
          'profile(9#31#"strategy for profiling")' ...
          'FirstDown(-.01#%g#" vertical wheel step to gain contact")' ...
          ];  


cinM.add={
'gr:Ctc','Contact parameters', ...
      {'Kc','delta'}
'gr:Wheel','Wheel refinement parameters', ...
        {'Wref'}
'gr:s1','Slice definition', ...
    {'rail','pad','sleeper','sub','unit'}
'gr:Track','Track definition parameters', ...
      {'top','topCoarse','sw','quad','Lc','CLc','CWide','CDeep','unit','TGrad'}
'gr:SimuTime','Time simulation parameters', ...
      {'dt','Vel','profile','FirstDown'}
'gr:All','Experiment parameters', ...
      {'gr:s1','gr:Track','gr:Wheel','gr:Ctc','gr:SimuTime'}
      };
nmap('Map:Cin')=cinM;
% vhandle.uo('',C3.info,rail19('nmap.Map:Cin'))

%% #UniS : hyper reduction uniaxial test cases -2

RT=struct('nmap',vhandle.nmap);
li={'CamMesh';';'
    'SimuCfg{RO{NperPer12k,Nper8 5,snap100,freq20},SigA,Exp{4u,.4,uva110,rt-1e-3}}'
      'RunCfg{rail19($mo1,$RO,SolveHrRun{run,hr{1m,100u,chall,kinStra0},runhr{to0}})}'};
RT.nmap('FullRed')=li;

%% #UniS.vt : applied load virtual test -3
RT.nmap('dt')=1e-5; 
RT.nmap('Reduce')='nl_solve(ReducFree -Float2 -SetDiag -SE -Tgt -HR)';
RT.nmap('SigA')='Sig{cnInput,Sin(1.5,20,TR1)}';RT.nmap('JacCoef')=1;
li={'CamMesh';';' % Model Gart (2 DofLoad) sdtweb d_fetime MeshGart 
     'SimuCfg{SigA,EigOpt{2 2 0},ModalNewmark{$dt$,10,fc,chandle1,BetaR1.5e-4}}';';'
     'RunCfg{Reduce}'};
RT.nmap('InitVT')=li;

%% #UniS.mesh variants -3
RT.nmap('MeshA')='MeshCfg{rail19(UniS{SimoA}),DofSetSine{A15,freq20,st3}}';
RT.nmap('MeshB')='MeshCfg{d_fetime(VolTrack{matMatCur,st3}),TopZ{}}';
RT.nmap('MeshC')='MeshCfg{d_fetime(VolTrack{matMatCur,st3}),TopFZ{}}';


RT.nmap('SigA')='Sig{cnInput,Sin(15,20,TR32)}';

RT.nmap('CamMesh')=RT.nmap('MeshA');

RT.nmap('RedA')='rail19($mo1,$RO,SolveHrRun{runhr{dt10u,to0,zea},vcompa})';
RT.nmap('RedB')={'RunCfg{rail19($mo1,$RO,SolveHrRun{runhr{dt$dt$u,to0,ze$ze$,outResult}})}'};
RT.nmap('RangeLoopOpt')=struct('RangeLoopResKeys',{{'ObsT'}});

nmap('UniS')=RT; 

%% #nmap.Cst : constants to be reused
nmap('Ctc21')=struct('delta',20,'Fl',1e6,'Kc',-2.3e9);
nmap('CMsh21')=struct('CRailEdge',.1,'Vel',20,'ToolTip','xxx');

 %% Without eclisse
 if exist('rail19','file') % Append
   r2=GetKV(rail19('nmap'));
   r2(ismember(r2(:,1),nmap.keys),:)=[];
   append(nmap,r2);
 end
 ecM=useOrDefault(nmap,'Map:Slice');
 li= {'SecLab','xstart','xend','lc';
     'ra',-300,[],15
     'ra+s',-127.5,[],15
     'ra',127.5,[],15
     '',300,[],15};
 ecM('Ec0')=li;

%% #nmap.Trk configurations 
  nmap('Trk21ref')=vhandle.nmap.RT({ ...
    'Ref21','U30{5,Gc,tc-350_400}:Ec41{Air}:W2{XaZa}';
    'Coarse21','U30{5,Gc,tc-500_400,lc100}:Ec41{Air}:W2{XaZa,rigid}';
    'Coarse','U30{5,Gc,tc-500_400,lc100}:E0{Air}:W2{XaZa,rigid}';
    'SnapExp',{'MeshCfg{rail19(Ref21):21ref}', ...
     'RunCfg{rail19(SolvePadIO),rail19(SolveTimeB),rail19(SolveSnap{testA,1000,200})}'}
    'CoarseExp',{'MeshCfg{rail19(Coarse21):21ref}', ...
     'RunCfg{rail19(SolvePadIO),rail19(SolveTimeB)}'}
    'CurExp','SnapExp'
    'Map:Cin',nmap('Map:Cin');
    'Ctc',nmap('Ctc21');'CMsh',nmap('CMsh21');
      },'ToolTip','Reference transient');
  nmap('Trk24res')=vhandle.nmap.RT({ ...
    'Res24','U30{1}:W2{XaZa}';
    'DownExp',{'MeshCfg{rail19(Res24):21ref}', ...
         'RunCfg{}'}
    'CurExp','DownExp'
    'Ctc',nmap('Ctc21');'CMsh',nmap('CMsh21');
      },'ToolTip','Wheel down test');


  nmap('Trk21HakPos')=vhandle.nmap.RT({'HakPos','U30{7,Gc,tc-3500_1500}:Ec41{Air}:W2{XaZa}';
    'CurExp',{'MeshCfg{rail19(HakPos):21ref}', ...
     'RunCfg{rail19(SolvePadIO),rail19(SolveTimeB),rail19(SolveSnap{testA,1000,200})}'}
   },'ToolTip','xxx');

 nmap('Trk23PadSN')=vhandle.nmap.RT({ ...
  'FineExp',{'MeshCfg{rail19(U30{5,Gc,tc-700_300,$Pad$}:Ec41{Air}:W2{XaZa}):21ref}';
   'RunCfg{rail19(SolvePadIO),rail19(SolveTimeB)}'};
  'CoarseExp',{'MeshCfg{rail19(U30{5,Gc,tc-700_300,lc100,$Pad$}:Ec41{Air}:W2{XaZa}):21ref}';
   'RunCfg{rail19(SolvePadIO),rail19(SolveTimeB)}'};
  'CoarseExpS',{'MeshCfg{rail19(U30{5,Gc,tc-700_-615,lc100,$Pad$}:Ec41{Air}:W2{XaZa}):21ref}';
   'RunCfg{rail19(SolvePadIO),rail19(SolveTimeB)}'};
  'CoarseExpN',{'MeshCfg{rail19(U30{5,Gc,tc-1000_1000,lc100,$Pad$}:Ec0:W2{XaZa,in5}):21ref}';
   'RunCfg{rail19(SolvePadIO),rail19(SolveTimeB)}'};
  'CoarseExpNb',{'MeshCfg{rail19(U30{5,Gc,tc-1000_1000,lc100,$Pad$}:Ec0:W2{XaZa,in2}):21ref}';
   'RunCfg{rail19(SolvePeriod{rred2:9}),rail19(SolvePadIO),rail19(SolveTimeB)}'};
  'Map:Cin',nmap('Map:Cin');'Ctc',nmap('Ctc21');'CMsh',nmap('CMsh21');
  'RangeLoopOpt',struct('ifFail','Error','RangeLoopResKeys',{{}});
  'PadIo23',1;'DoSaveMacro',1},'ToolTip','DOE on pad properties');
 %RT=nmap('Trk23PadSN');

 %% #Trk24Noise model and range -3
 nmap('Trk24Noise')=vhandle.nmap.RT({ ...
  'Ref21','U30{2,Gc,tc-700_300,PadFuSN{io4}}:Ec0{}:W2{XcZc}';
  'Map:Cin',nmap('Map:Cin')
  'BcList',struct('ToolTip','Define contacts, edit BC', ...
    'li',{{ ...
   ...% 'Case{reset}'
    'Case{DofLoad,Top,"rb{setname Wheel &y<-110,dir 1 3,curveDownForward,KeepDof}"}'
    'Case{FixDof,FixYRailMinMax,"proid13 -DOF2"}'
    'Case{FixDof,YSim,"inelt{proid1 10&selface & facing<-.9 0 -2e5 0} -DOF2"}'
    'Case{Pcond,Scld,p_contact(''PcondScld'')}'
    'InitQ0'; % use the InitQ0 in RangeEvt
    'CbRefWheel';'CbRefRail';'CbStickWheel';'CbCtcGen'
    }});
  'CurExp',{'MeshCfg{rail19(Ref21):None{BcList}}';
  'SimuCfg{"Imp{.1m,.1,chandle1,BetaR7e-6}"}'
  'RunCfg{rail19(SolvePadIO),Time}'};
  'PadIo23',1;'DoSaveMacro',1;
  });
 %'DownForward',struct('X',{{[0 .01 1.01]*2/20, ... % T=dist2/vel 20
 %   {'x';'z'}}},'Y',linspace(0,1,length(t))'*[1 -.1], ...
 %   'LabFcn','sprintf(''x%.4f z%.4f'',def.data(ch,2:3))','fun',[0 4]);
 C2=struct('X',{{[0;.1],{'x';'z'}}},'Xlab',{{'Time','dir'}},'Y',[0 0;-1e3 -1e3]');
 TimeOpt=struct('InitAcceleration','feval(rail19(''@status24''));');
 Range=fe_range('buildGrid',struct('TimeOpt',{{'V1',TimeOpt}}, ...
    'InitQ0',{{'D1','elem0(vect{x0,y0,z-.16,"selwithnode{setNameWheel}"})'}}, ...
    'DownForward',{{'V2',C2}}));
 RT=nmap('Trk24Noise');RT.nmap('RangeA')=Range;

%% #PadA : pad compression test cases -2

RT=struct('nmap',vhandle.nmap);
RT.nmap('MeshA')='MeshCfg{rail19(PadA2),PadA{va},PadA}';
RT.nmap('MeshB')='MeshCfg{rail19(PadA2),PadA{vb},PadA}';
RT.nmap('CamMesh')=RT.nmap('MeshA');

li={'CamMesh';';'
    'SimuCfg{RO{NperPer12k,Nper8 5,snap100,freq20},SigA,Exp{4u,.4,uva110,rt-1e-3}}'
     };

RT.nmap('FullRed')=li;
RT.nmap('InT')='Sig{cnInput,Table(@lin(0,4,5),@lin(-.1e-4,-2e-3,5),ilin)}';
li={'MeshA';';'
    'SimuCfg{Static{-1m,chandle1,jcallstep1,fcrail19@vhe,MaxIter2},InT}';';'
   'RunCfg{Time}'};
RT.nmap('Static')=li;

nmap('PadA')=RT; 
RO.CAM=CAM;

%% #MatDb
li={'Shaft',[1 fe_mat('m_elastic','SI',1)  200e9 .3 7829];
    'Eclisse',[4 fe_mat('m_elastic','SI',1)  200e9 .3 7829] % Fishplate
    'Bolt',[5 fe_mat('m_elastic','SI',1)  200e9 .3 7829] % Bolt
    'Screw',[11 fe_mat('m_elastic','SI',1)  200e9 .3 7829] % Vis

    'prwLine',[499 fe_mat('m_elastic','SI',1) 210e3 .3 0*7800e-30];
    'prrLine',[399 fe_mat('m_elastic','SI',1) 210e3 .3 0*7800e-30];
    'railCR',[398 fe_mat('m_elastic','SI',1) 210e3 .3 0*7800e-30];
   
    'Rail',[7 fe_mat('m_elastic','SI',1)  200e9 .3 7829  0 .004] % Rail Yield 800 MPa
    'Fish',[310 fe_mat('m_elastic','SI',1)  200e9 .3 7829  0 .004] % fishplate
    'Glue',[320 fe_mat('m_elastic','SI',1)  2e9 .45 1500  0 .01] % isolation glue
    'Wheel',[8 fe_mat('m_elastic','SI',1)  200e9 .3 7829 0 .004] % Roue Yield 800 MPa
    
    'PadOld',[9 fe_mat('m_elastic','SI',1)  100e6 .49 1000 0 .1] % rail pad, damping 0.1 kN/(m/s)
    'Pad20',[9 fe_mat('m_elastic','SI',1)  20e6 .3 1000 0 .1] % rail pad, damping 0.1 kN/(m/s)
    'Pad',[9 fe_mat('m_elastic','SI',1)  14e6 .49 1000 0 .05] % rail pad, damping 0.1 kN/(m/s)
    'PadOrtho',[9  fe_mat('m_elastic','MM',6) 14e3 14e3 14e3 0.45 .45 .45 50e3 50e3 14e3 ...
      1000e-9  0 0 0 0 .1]

    'Sleeper',[10 fe_mat('m_elastic','SI',1)  20e9 .2 2500 0 .02] % sleeper  E nu rho
    'SleepB',[10 fe_mat('m_elastic','SI',1)  20e9 .2 2500 0 .02] % sleeper  E nu rho
    'RSleeper',[10 fe_mat('m_elastic','SI',1)  20e9*1e6 .2 2500 0 .02] % Rigid sleeper

    'Ballast',[9 fe_mat('m_elastic','SI',1)  14e6 .45 1000 0 .1] 
    };

RT.nmap('MatCur')='m_hyper(urnSimoA{1,1,0,30,3,f5 20,g .33 .33,rho2.33n,unSI,isop100})';
%RT.nmap('MatZhu')='m_hyper(urnZhu{tyYeoh,C10 2.5264, C20 -0.9177, C30 0.4711, g1 0.5688, tau 2.635,rho2.33n,unSI,isop100})';
% m_hyper('urnzhu{Yeoh,C10 2.5264, C20 -0.9177, C30 0.4711,kappa 1000,rho2.33n,unSI,isop100}')
RT.nmap('MatZhu')='m_hyper(urnZhu{Yeoh,C10 2.5264, C20 -0.9177, C30 0.4711,kappa 1000,rho2.33n,unSI,isop100})';
RT.nmap('MatEZhu')='m_elastic(urnZhu{E15.2,nu.48,G5.05,rho2.33n,unSI,tyuMaxw,cells 8 .1 290 0 8 .1 390 0})'; % Elastic
RT.nmap('MatRafaelA')='m_hyper(urnSimoA{2,2,0,500,fv5,f50 200,g .033 .033,rho2.33n,unTM,isop100,tydfr_ident(matsimoa)})';

r2=vhandle.nmap(li,'Map:MatDb');
nmap('MatDb')=r2;  % see also sdtweb('dvMat')

% Element properties
li={'prrLine',[399 fe_mat('p_beam','SI',1) 2e-12 1e-4 1e-4 1e-6];% small place holder beam
    'railCR',[398 fe_mat('p_beam','SI',1) 2e-12 1e-4 1e-4 1e-6];% small place holder beam
     'prrEulSurf',[398 fe_mat('p_contact','SI',2) 0 2 1 3 ];% contact slave
    'prwLine',[499 fe_mat('p_beam','SI',1) 2e-12 1e-4 1e-4 1e-6];% small place holder beam
    'prwEulSurf',[498 fe_mat('p_contact','SI',2) 0 2 1 3 ];% contact master    
    'Rail',p_solid('dbval 301 d3 -3')
    'Fish',p_solid('dbval 310 d3 -3')
    'Glue',p_solid('dbval 320 d3 -3')
    'Pad',p_solid('dbval 101 d3 -3')
    'Sleeper',p_solid('dbval 201 d3 -3')

    'RailA',[301 fe_mat('p_beam','SI',1) 1e-5 3.05e-5 3.05e-5 60/8000];
    % sdtu.f.open('@onedrive/*/sncf*/e*/21*/rail_IN10208.pdf#page=49')
    % J I1 I2 A xxx J need check
   '36E1beam',[303 fe_mat('p_beam','SI',1) 1.1622e-05 1.0121e-5 1.501e-6 0.004619]; 
   '36E2beam',[304 fe_mat('p_beam','SI',1) 1.2228e-05 1.0201e-5 2.027e-6 0.004661]; 
   '40E1beam',[305 fe_mat('p_beam','SI',1) 1.6290e-05 1.3669e-5 2.621e-6 0.005217]; 
   '46E1beam',[306 fe_mat('p_beam','SI',1) 1.9393e-05 1.6411e-5 2.982e-6 0.005882]; 
   '46E2beam',[307 fe_mat('p_beam','SI',1) 1.9720e-05 1.6427e-5 3.293e-6 0.005894]; 
   '49E2beam',[308 fe_mat('p_beam','SI',1) 2.1147e-05 1.7963e-5 3.184e-6 0.006255]; 
   '50E1beam',[309 fe_mat('p_beam','SI',1) 2.3528e-05 1.9878e-5 3.650e-6 0.006416]; 
   '50E6beam',[302 fe_mat('p_beam','SI',1) 2.4146e-05 2.0178e-5 3.968e-6 0.006484];%UIC50
   '52E1beam',[310 fe_mat('p_beam','SI',1) 2.4051e-05 1.9709e-5 4.342e-6 0.006643];
   '54E1beam',[311 fe_mat('p_beam','SI',1) 2.6571e-05 2.3379e-5 3.192e-6 0.006977];
   '55E1beam',[312 fe_mat('p_beam','SI',1) 2.5688e-05 2.1504e-5 4.184e-6 0.007137];
   '60E1beam',[301 fe_mat('p_beam','SI',1) 3.5506e-05 3.0383e-5 5.123e-6 0.00767]; %UIC60
   %'UIC60beam',[301 fe_mat('p_beam','SI',1) 1e-5 3.0383e-5 5.123e-6 0.00767]; 

    'BallastA',[401 fe_mat('p_spring','SI',1) 50e6 0 0 0.05 0];

    % sdtu.f.open('@onedrive/*/sncf*/doc/R23_Stage_Hassan.pdf#page=43')
    'PadA', [501 fe_mat('p_spring','SI',1) 300e6 0 0 0.1 0];
    % Beams J I1 I2 A    hyp J=I1+I2
    % sdtu.f.open('@onedrive/*/sncf*/e*/21*/Sleeper_IN00213.pdf#page=116')
    % https://hal.science/hal-04894600/file/VJMech_21542-OnlineFirst.pdf#page=10
    % B2 = 8.13 MNm2, Msl=145.92 kg/m, SL=2.41 
    % Kfoundation : MNm-2 182.57, viscosity MNsm^2 24.4, 
    'M450beam',[301 fe_mat('p_beam','SI',1) 3.5506e-05 3.0383e-5 5.123e-6 0.00767];
    'SleeperA',p_beam('dbval 201 rect .26 .22'); % rect base height 

    'Mod3Ballast',[401 fe_mat('p_spring','SI',1) 50e6 0 0 0.2 0];
    'Mod3Sleeper',p_beam('dbval 201 rect .26 .22'); % rect base height 
    'Mod3Pad', [501 fe_mat('p_spring','SI',1) 250e6 0 0 0.1 0];
    'Mod3Rail',[301 fe_mat('p_beam','SI',1) 1e-5 1.8e-5 3.05e-5 60/8000];
    };  

r2=vhandle.nmap(li,'Map:ProDb');
nmap('ProDb')=r2;


%% IO 
 %% #IO23SCNF: sensor configuration for pad testing with SDT ----2
 R2=struct('InCh',...
  struct('ChassisName','','ModID',...
  {'Mod1','Mod1','Mod1','Mod1','Mod2','Mod2','Mod2','Mod2'},...
  'ChannelID',{'ai0','ai1','ai2','ai3','ai0','ai1','ai2','ai3'},...
  'SensType',[{'Hammer'},repmat({'Accelerometer'},1,6),{'LoadCell'}], ...
  'ElecUnit',repmat({'mV'},1,8),...
  'PhyUnit',[{'N'},repmat({'g'},1,6),{'N'}],...
  'Sensitivity',{0.2191 10 10 10 10 10 10 1},... %
  'Point',{'Hammer{in}','Tri1','Tri1','Tri1','Mono1','Tri2','Tri2','LoadCell'},...
  'Dir',{'N/A','+X','+Y','+Z','+X','+Y','+Z','N/A'},...
  'IEPE',[repmat({1},1,7) {0}]));
 nmap('IO23pad')=R2;

 % sdtm.stdNmapOut('call')
 if nargout==1;out=sdtm.stdNmapOut(nmap,key,nargout,CAM);
 elseif nargout>1;[out,out1,out2]=sdtm.stdNmapOut(nmap,key,nargout,CAM);
 else; sdtm.stdNmapOut(nmap,key,nargout,CAM);
 end

%% #end
elseif comstr(Cam,'wd')
 %% #wd : Resolve fullfile from ProjectWd ----------------------------2
 % d_rail('wd','UIC60_Sections.mat')
 wd={sdtu.f.safe('@d_rail.m'),'@sdtdata/rail19/mat/21_sections','@tempdir/rail19/mat/21_sections', ...
     '@onedrive/*/s*/ex*/21_sections'};
 if nargin==2&&ischar(varargin{2})
     out=sdtu.f.find(wd,varargin{2});
     if isempty(out);
         warning('did not find %s in %s',varargin{2},sdtm.toString(wd));
     end
     if iscell(out)&&isscalar(out);out=out{1};end
 else
  base_wd=sdtu.f.firstdir(wd);
  out=comgui('cd',fullfile(base_wd,varargin{carg:end}));
 end
elseif comstr(Cam,'pwd')
 %% #pwd : Resolve fullfile from ProjectWd ----------------------------2
 out=comgui('cd',fullfile(sdtroot('PARAM.Project.ProjectWd'),varargin{carg:end}));
 if nargout>1; out1=exist(out,'file');end 

elseif comstr(Cam,'jup')
%% #jup : jupyter notebook building -2
error('Obsolete')

%% #Latex #Tex #Hevea -------------------------------------------------------2
elseif comstr(Cam,'svg'); error('Use MathJax')    
elseif comstr(Cam,'latex')||comstr(Cam,'tex')||comstr(Cam,'hevea')

pw0=pwd;
%cd(fullfile(HOME,'tex'));
if contains(Cam,'cpfig')
 cd(sdtu.f.safe('@tempdir/sdtdemos/plots'))
 ls('d_rail_*png')
 sdtu.f.copyIfChanged(sdtu.f.safe('@tempdir/sdtdemos/plots/d_rail_*png'),sdtu.f.safe('@rail/tex/plots'))
end
wd=sdtu.f.firstdir('@sncf_ir/tex');cd(wd);wd=pwd;
st=fullfile(sdtcheck('SDTRootDir'),'tex');

if exist(st,'dir')
   % keywords, - between, but not at beginning
   if comstr(Cam,'hevea'); 
    RA=struct('module','SNCF-rail','root','dyrail','sdtfun', ...
        ['dyn_utils-dyn_solve-dyn_mesh-dyn_ui-dyn_post-nl_dynavoie' ...
       '-rail19-d_rail-railu'],'jup',0,'xml',1,'search',{{fullfile(pwd,'plots'), ...
       fullfile(pwd,'../../rail/tex/plots')}});
    lat('hevea',RA)
   else;
      lat('colortex');lat('_dyrail.tex-shortlog');
      !bibtex _dyrail
   end
else
 st=sprintf('%s nlsim',sd_pref('get','OpenFEM','LatexFcn','!pdflatex'));
 eval(st);
end
cd(pw0);
sdtweb('_link','xxxhbm_utils(''helpputall'')');
sdtweb('_link','xxxsd helpcursync helphbm');

elseif comstr(Cam,'tuto'); 
 %% #tuto : forward to sdtweb _tuto for handling -2
 r1=dbstack;eval(sdtweb('_tuto',struct('file',r1(1).name,'CAM',CAM)));
 if nargout==0; clear out; end
elseif comstr(Cam,'pcin');
 %% #pcind -2
 preRO={'key','ToolTip','DoOpt';
  'd_rail.Mesh.xxx','beam mass track slice model',[ ...
   'ncell(15#%g#"number of sleepers")' ...
   ]  };
 preOs={'key','ToolTip','os'
     'fe_homo.viewNodeLines','node lines', ...
      {'@PlotWd',{'@OsDic',{'ImToFigN','ImSw80','WrW49c'}}, ...
        '@ColorMap',{'ColorMapBand parula(4)'}}
   'd_rail.JicSpecA','initialize spectrogram',{ ...
     '@EndFcn','ii_mmif(''spectro{fmin10 2k,BufTime.1, overlap.9, tmin 0 100,windowhanning} -display13 -inNameTime -NewNameSpec'')', ...
     '@PlotWd',{'@OsDic',{'ImToFigN','ImSw80','WrW49c'}}, ...
     '@Link','{"iiplot(13).ax(1,4)",{ch},"ob2iiplot(2).ax(1,4)"}', ...
     '@Link','{"iiplot(2).ax(1,4)",{ch},"ob2iiplot(13).ax(1,4)"}' ...
     '@ua.Edit',struct('Interp','none'), ...
    }
   'd_rail.JicPSpec','initialize spectrogram',{ ...
     '@EndFcn','ii_mmif(''spectro{tmin 80 320,fmin0 300,BufTime1, overlap.9,windowhanning} -display14 -inNamePResp -NewNamePSpec'')', ...
     '@PlotWd',{'@OsDic',{'ImToFigN','ImSw80','WrW49c'}}, ...
     '@ua.Edit',struct('Interp','none'), ...
    }
   'd_rail.JicSpecB','initialize spectrogram',{ ...
     '@PlotWd',{'@OsDic',{'ImToFigN','ImSw80','WrW49c'}}, ...
     '@EndFcn','ii_mmif(''spectro{fmin200 4.8k,BufTime.1, overlap.9, tmin 0 100,windowhanning} -display13 -inNameTime -NewNameSpec'')', ...
     '@Link','{"iiplot(13).ax(1,4)",{ch},"ob2iiplot(2).ax(1,4)"}', ...
     '@Link','{"iiplot(2).ax(1,4)",{ch},"ob2iiplot(13).ax(1,4)"}' ...
     '@ua.Edit',struct('Interp','none'), ...
    }
   'd_rail.JicSpecD','initialize spectrogram',{ ...
     '@EndFcn','ii_mmif(''spectro{fmin400 2k,BufTime.05, overlap.95,zp10, tmin 0 100,windowhanning} -display13 -inNameTime -NewNameSpec'')', ...
     '@PlotWd',{'@OsDic',{'ImToFigN','ImSw80','WrW49c'}}, ...
     '@ii_legend',{'interpreter','none'}, ...
     '@Link','{"iiplot(13).ax(1,4)",{ch},"ob2iiplot(2).ax(1,4)"}', ...
     '@Link','{"iiplot(2).ax(1,4)",{ch},"ob2iiplot(13).ax(1,4)"}' ...
     '@ua.Edit',struct('Interp','none'), ...
    }
   'd_rail.JicSpecRem','initialize spectrogram',{ ...
     '@PlotWd',{'@OsDic',{'ImToFigN','ImSw80','WrW49c'}}, ...
     '@EndFcn','ii_mmif(''spectro{fmin200 4.8k,BufTime.1, overlap.9, tmin 0 100,windowhanning} -display15 -inNameTimeRem -NewNameSpecRem'')', ...
     '@ua.Edit',struct('Interp','none'), ...
    }
   'd_rail.JicTimeA','initialize Channel',{ ...
     '@ua.Edit',struct('Interp','none'), ...
     '@PlotWd',{'@OsDic',{'ImToFigN','ImSw80','WrW49c'}}, ...
     '@EndFcn','iicom(iiplot(2),''InitChannel'')'
    }
   'd_rail.JicStcA','initialize Channel',{ ...
     '@ii_legend',{'interpreter','none'}, ...
     '@PlotWd',{'@OsDic',{'ImToFigN','ImSw80','WrW49c'}}, ...
     '@EndFcn','iicom(iiplot(4),''InitChannel'')'
    }
   'd_rail.Jic.wire.HamAcc','show config',{
     '@PlotWd',{'@OsDic',{'ImToFigN','ImSw80','WrW49c'}}, ...
     '@EndFcn',['sdth.urn(''Tab{Cases,HamAcc}{Proview,on,deflen,.3,text,TestLab}'',cf);' ...
     'fecom(cf,'';colorfacew-alpha0-edgealpha.1;view4;viewh+10;viewv-10;textdof'')';
     ]
    }
   'd_rail.Jic.wire.s1a','show config',{
     '@PlotWd',{'@OsDic',{'ImToFigN','ImSw80','WrW49c'}}, ...
     '@EndFcn',['cf.sel=''Matid106:108'';sdth.urn(''Tab{Cases,s1a}{Proview,on,deflen,.3,text,TestLab}'',cf);' ...
     'fecom(cf,'';colorfacew-alpha0-edgealpha.1;view4;viewh+10;viewv-10;textdof'')';
     ]
    }
   'd_rail.Jic.viewStdFig','standard 80% ratio ',{
    '@OsDic(SDT Root)',{'ImToFigN','ImSw80','WrW49c'}}
   'd_rail.Jic.WW80','what you see it what you get',{
    '@PlotWd',{'@OsDic',{'ImSw80{@line,""}','WrW49c'}}, ...
   }
   'd_rail.Jic.viewVel','velocity',{
    '@line',{'linestyle','none','marker','+'},'@title',{'interpreter','none'}, ...
    '@axes',{'xgrid','on','ygrid','on'}, ...
    '@OsDic(SDT Root)',{'ImToFigN','ImSw80','WrW49c'}
   }
   'd_rail.Jic.viewXa','x view close to JIC',{
     '@EndFcn','fecom(''viewn-x'');'};
   'd_rail.Jic.viewZa','Z view close to JIC',{
     '@EndFcn','cf=feplot;iimouse(''view'',cf.ga,[ 4.688 -0.09371 282.9 4.688 -0.09371 141.4 0.00 1.00 0.00 2.14]);';
    }
 }; 

% cbM=RT.nmap('Map:Cb');
% cbM('viewSensTrain')=['cf=feplot(2);' ...
%     'sdth.urn(''Tab(Cases,Train){Proview,on,deflen,.3,text,TestLab}'',cf);' ...
%     ''];
% cbM('viewSensHammer')=['cf=feplot(2);' ...
%     'sdth.urn(''Tab(Cases,Ham){Proview,on,deflen,.3,text,TestLab}'',cf);' ...
%     'fecom(cf,'';colorfacew-alpha0-edgealpha.1;view4;textdof'')'];
% cbM('viewSensTop')=['cf=feplot(2);' ...
%     'sdth.urn(''Tab(Cases,Top){Proview,on,deflen,.3,text,TestLab}'',cf);' ...
%     'fecom(cf,'';colorfacew-alpha0-edgealpha.1;view3;textdof'')'];
% cbM('viewNodeLineR')= ...
%  'fe_homo(''viewNodeLines ci3 YFcn"@(Y)(1./max(abs(Y),[],2)).*real(Y)" scale semilogx'')';
% cbM('viewNodeLineA')= ...
%  'fe_homo(''viewNodeLines ci3 YFcn"@(Y)(1./max(abs(Y),[],2)).*abs(Y)" scale semilogx'')';



 sdtm.pInitPre([nargout exist('preRO','var') exist('preOs','var')]); % augment cinM/osM using preRO/preOs

elseif comstr(Cam,'idx')
 %% #idx manual indexing operations  d_rail('idxverb')
 if sdtm.Contains(Cam,'verb'); st1={'{verb}'};else;st1={};end
 sdtu.idx.pile(st1{:},'@sncf_ir/tex/*.tex');
 sdtu.idx.pile(st1{:},'@sdt/help/Dynavoie/*.html');
 sdtu.idx.pile(st1{:},'@dynavoie/*/*.m');
 sdtu.idx.pile(st1{:},'@dynavoie/tex/*.tex');
 sdtu.idx.pile(st1{:},'@sdt/help/rail/*.html');
 sdtweb('_link','tagI=sdth.urn(''tagI''); tagI(''(^dv.*|^dyn.*)'')');

elseif comstr(Cam,'cvs'); out=sdtcheck('revision'); 
elseif comstr(Cam,'@');out=eval(CAM);
elseif comstr(Cam,'keywords');
  %% #keywords -2
  tagI=sdth.urn('tagI');
  if ~isKey(tagI.tagM,'dyn_ui')&&exist('dyn_ui','file');d_rail('idx');end
  sdtu.idx.keywords(dbstack,[],varargin{2:end});
elseif ~isempty(CAM); error('%s',CAM);
end
end

%% #SubFunc


function RT=WheelTraj(varargin)
%% #WeelTraj computation of wheel trajectory
RT=varargin{1}; if isfield(RT,'Node');model=RT;RT=varargin{2};else;model=[];end

if 1==2 
 %% Obsolete 1
 RT.Tdown=.02;
 H=[RT.xstart linspace(RT.xstart+(RT.v(1)*1000*RT.Tdown),-50,length(RT.v))]; % The space steps
 T=[0 [diff(H(:,1:end))]./[RT.v*1000]]; % The time steps
 [a,b]=size(H);T1=cumsum(T);
 [a2,b2]=size(RT.v);
 RT.v=RT.v*1000;% To calculate acceleration need the first term
 %B=[0 RT.v(end)]'; %Boundary conditions to solve the equation of seconde degree
 B=[0 0 (RT.v(end)-RT.v(1))]';
 %A=[T1(end)^2 T1(end); T1(end)^3/3 T1(end)^2/2]; % The matrix 2x2 
 A=[RT.Tdown^2 RT.Tdown 1 ;T1(end)^2 T1(end) 1; (T1(end)^3/3 -RT.Tdown^3/3) (T1(end)^2/2 -RT.Tdown^2/2) T1(end)-RT.Tdown]; % The matrix 3x3 
 X=A\B; % Find the unknows of the equation
 f=@(t) X(1)*t.^2+X(2)*t+X(3); % The equation of the acceleration
 V1=@(t) (X(1)*t.^3)/3+(X(2)*t.^2)/2+X(3)*t+RT.v(end)-(X(1)*t(end).^3)/3-(X(2)*t(end).^2)/2-X(3)*t(end);
 v2=V1(T1(1,2:end));

 F=f(T1(1,2:end)); % discretization
 V1=@(t) (X(1)*t.^3)/3+(X(2)*t.^2)/2+X(3)*t+RT.v(end)-(X(1)*T1(end).^3)/3-(X(2)*T1(end).^2)/2-X(3)*T1(end);
 v2=V1(T1(1,2:end));
 T1=[T1 (T1(end)+(RT.xend-H(end))/RT.v(end))];
 F(1)=0;
 H=[H +[linspace(H(end)+0.001,RT.xend,length(RT.v))]];
 v2=[v2 [v2(end)*ones(1,length(RT.v))]];
 RT.v=[RT.v [RT.v(end)*ones(1,length(RT.v))]];
 T2=[0 [diff(H(:,1:end))]./[RT.v]];
 T3=cumsum(T2);
 RT.Cz2=struct('X',{{T3',{'Xu';'Xa';'Zu'}}}, ...
 'Y',[H; ... % position
 [[0 F [zeros(1,b2)]]]; % Acceleration on mm/ms^-2
 [-0  -ones(1,(length(H)-1))]*0.075]'); % Vertical traj
 RT.vz0=diff(RT.Cz2.Y(1:2,3))/diff(RT.Cz2.X{1}(1:2))
elseif 1==3
 %% Obsolete 2 
 t=(0:RT.dt:RT.V.X{1}(end))';
 v=interp1(RT.V.X{1},RT.V.Y,t,'linea','extrap');
 x=RT.xstart+cumsum(v*RT.dt);
 RT.v=RT.v*1000;% To calculate acceleration need the first term
 V=RT.V; V.Y=V.Y*1000;%V.X{1}(2)=RT.Tdown; % V in m/s mesh in mm
 Fu=feval(nlutil('@cubeInterp'),'fu',V);
 dFu=feval(nlutil('@cubeInterp'),'dfu',V);
 H=cumsum(Fu(t))*RT.dt;H=H-H(1)+RT.xstart;
 H(H>RT.xend)=[];t(length(H)+1:end)=[];
 RT.Cz=struct('X',{{t,{'Xu';'Xa';'Zu'}}}, ...
 'Y',[H ... % position
  dFu(t) ... % Acceleration on mm/ms^-2
  [-0;-ones((length(H)-1),1)]*0.075]); % Vertical traj
 RT.vz0=-3.75;
%figure(1);plot(RT.Cz2.X{1},RT.Cz2.Y(:,2),'--',RT.Cz.X{1},RT.Cz.Y(:,2),'-')
%figure(1);plot(RT.Cz2.X{1},RT.Cz2.Y(:,1),'--',RT.Cz.X{1},RT.Cz.Y(:,1),'-')

 %figure(1);plot(t,dFu(t));
  
end

if ~isempty(model)
 Cz=RT.Cz; % possibly set opt.OutputFcn to select output time steps
 %% set curves based on Cz
 r1=fe_case(model,'stack_get','dofset');
 if isempty(r1) % xaza
  i1=strcmpi(Cz.X{2},'Xa');
  if nnz(i1)==0;error('Expecting Xa');
  else;
   r2=Cz; r2.Y(:,~i1)=[]; r2.X{2}(~i1)=[];
   model=fe_case(model,'SetCurve','Xa','Xacurve',r2);
  end
  r2=struct('X',{{[0;Cz.X{1}(end)],{'Fz coef'}}},'Y',[1;1]);
  model=fe_case(model,'SetCurve','Za','Zacurve',r2);
 elseif strcmpi(r1{1,2},'XuZu')
  if size(Cz.Y,2)~=2; error('Mismatch');end
  model=fe_case(model,'SetCurve','XuZu','XZ',Cz);
 elseif strcmpi(r1{1,2},'XaZu')
  %% xa, zu define curves for horizontal acceleration and vertical disp
  %  model=fe_case(model,'SetCurve','Xa','Xacurve',Cz);model.info.Cz=Cz;
  i1=strcmpi(Cz.X{2},'Xa');
  if nnz(i1)==0;error('Expecting Xa');
  else;
   r2=Cz; r2.Y(:,~i1)=[]; r2.X{2}(~i1)=[];
   model=fe_case(model,'SetCurve','Xa','Xacurve',r2);
  end
  i1=strcmpi(Cz.X{2},'Zu');
  if nnz(i1)==0;error('Expecting Zu');
  else;
   r2=Cz; r2.Y(:,~i1)=[]; r2.X{2}(~i1)=[];
   model=fe_case(model,'SetCurve','Zu','Zucurve',r2);
  end  
 elseif strcmpi(r1{1,2},'XaZa')
  %% xa, za define curves for horizontal and vertical acceleration

  i1=strcmpi(Cz.X{2},'Xa');
  if nnz(i1)==0;error('Expecting Xa');
  else;
   r2=Cz; r2.Y(:,~i1)=[]; r2.X{2}(~i1)=[];
   model=fe_case(model,'SetCurve','Xa','Xacurve',r2);
  end
  i1=strcmpi(Cz.X{2},'Zu');
  if nnz(i1)==0;error('Expecting Zu');
  else;
   r2=Cz; r2.Y(:,~i1)=[]; r2.X{2}(~i1)=[];
   model=fe_case(model,'SetCurve','Zu','Zucurve',r2);
  end  
  dbstack; keyboard;
 else;error('Not a valid case')
 end
 q0=stack_get(model,'','q0','g');
 if isempty(q0) 
  %% Initialize at trajectory
  mo2=model;mo2.Elt=feutil('removeelt proid2 3',mo2);[C1,DOF]=fe_mknl('initNoCon',mo2);
  q0=struct('def',C1.DOF*0,'DOF',C1.DOF);
  i1=fe_c(q0.DOF,feutil('findnode proid 1 8',model)+.01,'ind');
  i2=strcmpi(Cz.X{2},'Xu');
  q0.def(i1,1)=Cz.Y(1,i2); % Initial wheel position
  q0.def(i1,2)=diff(Cz.Y(1:2,i2))/diff(Cz.X{1}(1:2));% Initial X velocity
  i1=fe_c(q0.DOF,feutil('findnode proid 1 8',model)+.03,'ind');  
  q0.def(i1,2)=RT.vz0;% Initial vertical velocity
  model=stack_set(model,'info','q0',q0);
 end
 if isfield(RT,'q0')
  RT.q0=feutilb('placeindof',q0.DOF,RT.q0);
  if size(RT.q0.def,2)<2; RT.q0.def(:,2)=q0.def(:,2);end
  model=stack_set(model,'info','q0',RT.q0);
 end
 RT=feutil('rmfield',RT,'v'); 
 model.info=RT; RT=model;
end % Fill model 

end


function EndMark(ga)
%% #EndMark : space frequency cleanup
if nargin==0;ga=handle(evalin('caller','gf'));else; ga=handle(ga);end
gf=get(ga,'parent');cf=get(gf,'userdata');
ua=get(ga,'userdata');
XF=cf.Stack{ua.sList{1}};
delete(findobj(ga,'tag','now'));
if isfield(ua,'XSetLim');x=ua.XSetLim;else; x=ga.XLim;end
h=line((min(x)*1.005+max(x)*-.005)*ones(size(XF.Y,2),1), XF.X{2},'marker','.', ...
    'linestyle','none','color','r','parent',ga,'tag','now');
axis tight;
c13=iiplot(13,';'); i1=find(contains(c13.Stack(:,2),'SF'));
C1=c13.Stack{i1,3};
% find sensor position
if contains(C1.name,'vzHf')
 PosAcc=([4.4000 4.4000 4.8000 4.8000 22.8000 22.8000 4.8000 4.8000 22.8000 ...
  22.8000 4.0400 4.5000 4.5000 4.4500 5.1000 5.1000 5.0500 5.7000]-3.9)/0.6;
elseif contains(lower(C1.name),'vzlf')||contains(lower(C1.name),'vyhf')
 PosAcc=([4.4000 4.4000 4.8000 4.8000 4.8000 4.8000 22.8000 22.8000 22.8000 ...
  22.8000 4.0400 4.5000 4.5000 4.4500 5.1000 5.1000 5.0500 5.7000]-3.9)/0.6;
elseif contains(lower(C1.name),'mod3')
 PosAcc=[0.3 0.9 1.2 1.5]/0.6;
else
 PosAcc=[];
end

if ~isempty(PosAcc)
 h = findobj(gca,'Type','ConstantLine');
 if ~isempty(h)
  i2=find(contains({h.InterceptAxis},'y'));
  h(i2).Value = PosAcc(c13.ua.ch);
 else
  yline(PosAcc(c13.ua.ch),'k--','LineWidth',1.5);
 end
end
 
% reverse plot for S+32 sensors
if iscell(C1.X{3})&contains(C1.X{3}(c13.ua.ch,1),'32')
 set(gca,'YDir','reverse')
end

% Resonances drawing 
gae24('ExpXlines{ci2,TypeVert}')

if 1==2
 c13.ua.YFcn=@(Y)log10(abs(Y));

 Y=c13.Stack('vZlf-SF').Y(:,:,c13.ua.ch);
 r2=mean(abs(Y),1); [~,i2]=max(r2); % position of highest mean response
 Y=log10(abs(Y));% Y=Y-Y(:,i2);
 go=handle(c13.ua.ob(1));
 set(c13.ua.ob(1),'ZData',Y','CData',Y')

 % work on phase
 Y=c13.Stack('vZlf-SF').Y(:,:,c13.ua.ch);
 r2=mean(abs(Y),1); [~,i2]=max(r2); % position of highest mean response
 Y=unwrap(angle(Y),[],1);Y=Y-Y(:,i2); %Y(abs(Y)>pi)=NaN;
 go=handle(c13.ua.ob(1));
 set(c13.ua.ob(1),'ZData',Y','CData',Y')
 a=([-40 0]);zlim(a);clim(a);
end
end

function     [Time,ta,ev2,vel]=getShown(c2,ev2);
 %% #getShown 
     Time=c2.Stack{'Time'}; ta=Time.Source.Range;
     if nargin>1&&isfield(ev2,'jTrain');jPar=find(ta(:,'jTrain')==ev2.jTrain);
     else
      uo=get(c2.ua.ob(1),'userdata');  jPar=uo.Sub.yRef(2).subs{3}; 
     end
     ev2=getEvt(ta,jPar);
     st1=sprintf('^%i_',ev2.jTrain);     r1=ta.param.vel.data; 
     %if length(r1)~=size(ta,1)
      for j3=1:length(r1)
        if isfield(r1{j3},'name')&&sdtm.regContains(r1{j3}.name,st1)
          vel=r1{j3};break;
        end
      end
     ev2.jPar=find(ta(:,'jTrain')==ev2.jTrain);
end