function [out,out1]=t_rail(varargin)

% t_rail: non regression testing for rail applications
%
% <a href="matlab:d_rail('nmap')">List configurations</a>
% <a href="matlab:d_rail('MeshDb')">Mesh database</a>

%  Etienne Balmes, Guillaume Vermot des Roches
% Copyright SDTools & SNCF I&R, 2019-2025

%#ok<*ASGLU,*NASGU,*NOSEM,*NBRAK>
obj=[];evt=[];
if nargin==0; help t_rail
 % t_exp19('RefPCIn');

    return; 
else; [CAM,Cam]=comstr(varargin{1},1);carg=2;
end

if comstr(Cam,'ref');[CAM,Cam]=comstr(CAM,4);
%% 

if comstr(Cam,'mesh')
%% #RefMesh check examples

sdtu.logger.status('CmdDisp','on'); % Turn logViewer on
RT=d_rail('nmap.Trk21ref');nmap=RT.nmap; 
%sdtweb d_rail 'MeshDOE' / sdtweb railu nameToMeshRO
% nmap('Ref21')
RT.nmap('CurExp')={'MeshCfg{d_rail(Ref21):21ref}','RunCfg{feplot}'};
sdtm.range(RT)
fecom showFiPro

railu.RailSection('60-E1')
railu.RailSection('U30_Sections.mat#ra')

matgui('jpl.asMd')

sdtweb('_link','t_dynavoie(''SliceTest'')')


elseif comstr(Cam,'jiccfg')
%% #RefJicCfg : history of jic Mesh configurations

PA=dyn_ui('paramvh');projM=PA.nmap;
meshM=projM('Map:MeshCfg'); 
if ~isa(meshM,'vhandle.nmap');
    meshM=vhandle.nmap;projM('Map:MeshCfg')=meshM;
end
%% version with kballast too high 
%sdtm.urnCb(RT.nmap,'Map:Cb.viewSensTop');
RM2=struct('half',0,'RailX',-300:50:300,'SlX',0, ...
    'RailName','UIC60_Sections.mat#UIC60_U91ra','SleeperName','COSTU31NAG', ...
    'PadType','SN','repMat','{Pad<Pad20}', ...
    'SMass',235,'k_ballast',2e8,'Or_tr',[0 759.4 0.2]/1000, ...
    'store','s1','MeshKey','s1Pad8b');
RM2.mFilt={'Name','Indices','color';
      'Sry',[4 5 12 21],[];'Sz',[3 2 1 6 11 16 24],[];'So',[25:31 34],[]
      'Rya',[7 9],[1 0 0];'Rys',[8 10],[1 0 0];
      'Rrxs',[13 15],[0 0 1];'Rrxa',[14 17 18],[0 0 1];
      'Rzs',[19 22],[0 1 0];'Rza',[20 23],[0 0 1];
      'Rby',[32 33 35 36],[0 1 1]
      }; % give mode names based on analysis of k_c=1/2cell
meshM(RM2.MeshKey)=RM2; 

RM=struct('RailX',-1500:50:1500, ...
    'SlX',[-1200 -630 -150 150 630 1200]/1000, ... % cumsum([150 480 570])
    'RailName','UIC60_Sections.mat#UIC60_U91ra+e', ...
    'store','joint','MeshKey','joint');
meshM(RM.MeshKey)=RM; 

if 1==2

RM=struct('half',0,'RailX',-1500:50:1500, ...
    'SlX',[-1200 -630 -150 150 630 1200]/1000, ... % cumsum([150 480 570])
    'RailName','UIC60_Sections.mat#UIC60_U91ra+e','SleeperName','COSTU31NAG', ...
    'PadType','SN','repMat','{Pad<Pad20}','store','joint', ...
    'SMass',235,'k_ballast',2e8,'Or_tr',[0 759.4 0.2]/1000,'MeshKey','JicPad8');
meshM(RM.MeshKey)=RM; 
RM2=struct('RailX',-300:50:300,'SlX',0,'RailName','UIC60_Sections.mat#UIC60_U91ra', ...
    'store','s1','MeshKey','Slice');
RM2.mFilt={'Name','Indices','color';
      'Sry',[4 5 12 21],[];'Sz',[1 6 11 16 24],[];'So',[25:31 34],[]
      'Rya',[7 9],[1 0 0];'Rys',[8 10],[1 0 0];
      'Rrxs',[13 15],[0 0 1];'Rrxa',[14 17 18],[0 0 1];
      'Rzs',[3 19 22],[0 1 0];'Rza',[2 20 23],[0 0 1];
      'Rby',[32 33 35 36],[0 1 1]
      }; % give mode names based on analysis of k_c=1/2cell
meshM(RM2.MeshKey)=RM2; 
end 
%SMass 235, 600
% struct('half',0,'RailX',-300:50:300, ...
%     'SlX',0,'RailName','UIC60_Sections.mat#UIC60_U91ra','SleeperName','COSTU31NAG', ...
%     'PadType',RM.PadType,'repMat',RM.repMat,'store','s1', ...
%     'SMass',RM.SMass,'k_ballast',2e8,'Or_tr',[0 759.4 0.2]/1000)



elseif comstr(Cam,'period')
%% #RefPeriod : reactivate periodic computations on one sleeper

RT=rail19('nmap.Trk23Period');nmap=RT.nmap; 
sdtm.range(RT); mo2=RT.nmap('CurModel');SE=mo2;
fe_case(mo2,'info')

RD=fe_range('BuildGrid',struct('ncx',linspace(100,2.01,30)));
RD.freq=logspace(3,log10(3e5),100);mo2=stack_set(mo2,'info','EigOpt',[5 40 0]);
[def,hist]=fe_homo('dftDisp',mo2,RD);
hist.Ylab={'Frequency','Hz'};
cdm.urnVec(hist,'{x,1}{y,:}{gf30}');set(gca,'xscale','log')
def.Range.param.ak.LabFcn='';def.Range.param.kx.LabFcn='';
def.Range.param.ncx.LabFcn='sprintf('' %i@lx=%.2f m'',nnz(def.data(1:ch,2)==def.data(ch,2)),val*.6)';
[~,i1]=sortrows(def.data,[2 1]); d2=fe_def('subdef',fe_homo('dftDefLong',def),i1);

RD=struct('mno',(0:4)','cf',102,'ci',112,'ViewHist',hist);
%fe_homo('dfpViewHist',RD,RD.ViewHist);

fe_homo('dfpInitSelDef',SE,d2,RD);fecom colordataevala-edgealpha.1;
fecom('animcolorinstant');
a=comgui('iminfo',102);%

else;
        sdtweb('_link','sdtweb(''t_exp19'',''ref'')');
end


elseif comstr(Cam,'cvs'); out=sdtcheck('revision'); 
elseif comstr(Cam,'@');out=eval(CAM);
elseif ~isempty(CAM); error('%s',CAM);
end
end



