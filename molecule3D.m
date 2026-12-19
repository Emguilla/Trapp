function axout = molecule3D(POSCAR,aLim,bLim,cLim,varargin)
%==================================================================================================================================%
% molecule3D.m: Draw 3D molecules (v3.4) (based on André Ludwig's - aludwig@phys.ethz.ch - 2020 molecule3D script)
%               (https://www.mathworks.com/matlabcentral/fileexchange/55231-molecule3d). Retrieved December 3, 2020.
%==================================================================================================================================%
% Version history:
%   version 1.2 (03/12/2020) - Creation
%       author: André Ludwig (aludwig@phys.ethz.ch)
%   version 1.3 (20/08/2025) - Added many bond length between elements, along with additional colors
%       author: EYG
%   version 2.0 (26/08/2025) - Complete overhaul of the code. Properties of atoms (colours, radii, bond length, ...) are now stored
%       author: EYG             in arrays and matrices which indices points to the atomic number of the elements. The input is now 
%                               a POSCAR structure. Many optional arguments have been implemented, such as the sphere resolution, 
%                               the choice between van der Waals or covalent radii, ... (see below). Visuals can be drawn directly 
%                               from this function instead of using the previous VESTA wrapper.
%   version 2.0.1 (01/09/2025) - The light position modification in the different viewing modes are now conditional to the use of
%       contrib: EYG                lights.
%   version 2.0.2 (04/09/2025) - Modification of the boundary duplication, previously too many cell were added in the positive
%       contrib: EYG                direction of all axes. In addition, the pair checking loops indices "p" and "q" only runs on the
%                                   Z that are present in the "Z" field of the POSCAR structure, instead of all atomic number 
%                                   (ranging from 1 to 118).
%   version 2.0.3 (24/09/2025) - Modification of the x/y/zlim in the case of non-periodical rendering IF there is no lattice vector
%       contrib: EYG                displayed: the limits are set to the extreme positions of the atoms in the POSCAR structure.
%   version 2.0.4 (29/11/2025) - Add bond length of Si, Ca, Pb and S and their colour according to the Jmol CPK convention. In
%       contrib: EYG                addition, the x/y/zlim are now set by the vertices of the lattices, or the extremes atoms
%                                   positions when requesting to display the lattice vectors.
%   version 2.1 (02/12/2025) - Add vdW bonding to the rendering, but only between O and H atoms, when the distance is above the OH
%       author: EYG            distance for covalent bonding and below the maximum van der Waals bond distance set to 2 Angstrom
%   version 2.2 (02/01/2026) - Fixing of X/YLim bug for 2D "lattice_vec" option, and the deletion of atom outside the boundaries
%       author: EYG             only occurs when periodicity is enabled.
%   version 2.3 (14/01/2026) - Modification of the default value of lattice_vec to display the 3D lattice vectors and highlight the 
%       author: EYG             cell by default. The individual lattice within a supercell can now be shown. In addition, the 
%                               absence of the a/b/cLim arguments of the fonction defaults to [0;1].
%   version 2.3.1 (22/01/2026) - Adjustment to latest update: the 3D lattice vectors are only shown if the limits contain at least 
%       contrib: EYG                the first unit cell. 
%   version 2.3.2 (19/02/2026) - The duplication of the unit cell and its subsequent cuts are performed in subPOSCAR. In addition,
%       contrib: EYG                the rendering can now be performed even in the event there are no distances below the bond 
%                                   threshold.
%   version 2.3.3 (09/03/2026) - The data related to the atoms and molecules is now generated (then stored) outside of molecule3D,
%       contrib: EYG                to allow for modularity of these informations. 
%   version 3.0 (26/04/2026) - Volumetric data can now be plotted, with specific isovalues.
%       author: EYG
%   version 3.1 (02/07/2026) - Add optional argument to enable periodic boundary conditions on volumetric data, the default being 
%       author: EYG             that the volumetric data is only shown in the lattice cell (previously PBCs were shown by default).
%   version 3.1.1 (08/07/2026) - Add check that a/b/cLim values are specified in increasing order.
%       contrib: EYG
%   version 3.2 (09/07/2026) - Bug fix for the optional arguments: if the entry is a string, it gets converted to a character array
%       author: EYG
%   version 3.3 (06/09/2026) - The opt. arg. "save" has been splt in two: "sv_format" and "sv_filename".
%       author: EYG
%   version 3.4 (19/12/2026) - Add optional argument to partially mask atoms, with a control on the opacity of the bonds and atoms. 
%       author: EYG             In addition, the figure size can be required to fill the whole screen ("fullscreen" argument set to 
%                               true).
%==================================================================================================================================%
% args:
%   POSCAR:             POSCAR structure, or path+filename of a POSCAR file
%   aLim, bLim, cLim:   Limits of the structure (in direct coordinates) along the a, b and c vectors
%   opt. args:          'sv_filename', followed by the name of the file where the rendering should be saved.
%                           (default:"standard")
%                       'sv_format', followed by the format to which the 3D model must be saved (e.g. "png", "svg", ...)
%                           (default: "svg")
%                       'periodic', followed by true or false to enable or disable periodic folding of the model into the lattice. 
%                           Note: turning the periodicity off allows to show atoms outside the unit cell, as they appear on the
%                           "positions" field of the POSCAR structure.
%                           (default: true)
%                       'rotate_view_angle', followed by a vector [theta,phi] to rotate the camera from its default direction
%                           (default: the model is shown from the spherical coordinates [19.5,9])
%                       'multi_view', followed by true or false to display additional camera direction in the normal plane to x, y
%                           and z.
%                           (default: false)
%                       'verbose', followed by "on" or "off" to display information about the rendering (timing and number of atoms)
%                           (default: "off")
%                       'lattice_vec', followed by 2D or 3D to display the limit of the cell as defined in the POSCAR structure
%                           Note: The 2D case implicitely assumes the system to be parallel to the xOy plane !
%                           (default: no lattice is shown)
%                       'bond_radius', followed by the diameter of the cylinder that represents the bond.
%                           Note: if the 'style' is set to 'liquorice', this tag also sets the radii of the atoms
%                           (default: RC=0.1)
%                       'smoothness', followed by the number of faces used to model the spheres and cylinders
%                           (default: NS=50, NB=50)
%                       'lights', followed by "on" or "off" to turn on/off the lights. 
%                           (default: "on")
%                       'style', followed by the style of representation of the atoms and bonds. Possible choices are:
%                           --> "ballstick" or "covalent": usual representation using balls and sticks, using the covalent radii 
%                               of the chemical elements.
%                           --> "van der Waals": use the van der Waals radii in a ball-and-stick representation
%                           --> "liquorice": modeling using only sticks, no balls shown
%                           --> "large": radii are twice as big as with the "ballstick" option 
%                       'volumetric_data', followed by a rank-3 table. If activated, the volumetric_data is set to true.
%                           (default: "none", and volumetric_data=false)
%                       'isovalues', followed by an array containing the isovalues at which the volumetric data must be plotted.
%                           (default: "min(Vol3D(:))+[10 50 90]*(max(Vol3D(:))-min(Vol3D(:)))"
%                       'colormap', followed by a string to specify which colormap is wanted
%                           (default: RYB colormap)
%                       'fullscreen', followed by true or false to specify whether the figure should be displayed fullscreen
%                           (default: false)
%                       'shadow', followed by the indices of the atoms to be partially masked.
%                           (default: empty vector)
%                       'shadow_cyl_intensity', followed by the intensity of the mask on the bonds ("0" correspond to fully masked)
%                           (default: FaceAlphaCyl=0.5)
%                       'shadow_sph_intensity', followed by the intensity of the mask on the atoms ("0" correspond to fully masked)
%                           (default: FaceAlphaSph=0.5)
%==================================================================================================================================%
load('ptable.mat')
load('colormaps.mat');
%==================================================================================================================================%
% Parameters for the modeling : maximum interatomic distance, atoms colours and radii
%==================================================================================================================================%
DBOND=ptable.bond_length;
% Set maximum bond distance 
DBOND_MAX=max(DBOND(:)); 
% Set maximum van der Waals bond distance between O and H
DBOND_vdW_OH_MAX=2;

atcol=ptable.color;

covrad=ptable.covrad;
vdwrad=ptable.vdwrad;
%==================================================================================================================================%
% Handling of the mandatory parameters
%==================================================================================================================================%
% If the POSCAR input is a character string, the corresponding file is read into a POSCAR structure
if ischar(POSCAR)
    POSCAR=readPOSCAR(POSCAR);
end
% If the limits are not specified, default to [0;1]. Also check that values are given in a increasing order
if ~exist('aLim','var')
    aLim=[0 1];
else
    if aLim(1)>=aLim(2)
        error('aLim values should be specified in increasing order!')
    end
end
if ~exist('bLim','var')
    bLim=[0 1];
else
    if bLim(1)>=bLim(2)
        error('bLim values should be specified in increasing order!')
    end
end
if ~exist('cLim','var')
    cLim=[0 1];
else
    if cLim(1)>=cLim(2)
        error('cLim values should be specified in increasing order!')
    end
end
%==================================================================================================================================%
% Initialisation of the default parameters and handling of the optional arguments
%==================================================================================================================================%
save_data=false;
sv_format='svg';
sv_fn='standard';
periodic=true;
rotate_view_angle=[0 0];
isovalues_set=false;
default_view_angle=[19.5 9];
multi_view=false;
VolPBC=false;
volumetric_data=false;
verbose=false;
clrmap=c_jet;
lattice_vec3D=true;
lattice_vec2D=false;
supercell=false;
RC = 0.1; % Bond cylinder radius
NS = 50; % Number of faces on the spheres
NB = 50; % Number of faces on the cylinders
lights=true;
style='ballstick';
fullscreen=false;
FaceAlphaCyl=0.5;
FaceAlphaSph=0.5;
shadow_atoms=[];
clrmap=[0 0.4470 0.7410;0.9290 0.6940 0.1250;1 0 0];
% Reading of the optional argument
if exist('varargin','var')
    for p=1:2:length(varargin)
        if isstring(varargin{p})
            varargin{p}=char(varargin{p});
        end
        if isstring(varargin{p+1})
            varargin{p+1}=char(varargin{p+1});
        end
        switch lower(varargin{p})
            case 'sv_format'
                save_data=true;
                sv_format=varargin{p+1};
            case 'sv_filename'
                save_data=true;
                sv_fn=varargin{p+1};
                if strcmpi(sv_fn(1),'.')
                    warning('Unrecognized file format. Defaulting to "svg".')
                end
            case 'periodic'
                if ~varargin{p+1}
                    periodic=false;
                end
            case 'rotate_view_angle'
                default_view_angle=[0 0];
                rotate_view_angle=varargin{p+1};
            case 'multi_view'
                if varargin{p+1}
                    multi_view=true;
                end
            case 'verbose'
                if strcmpi(varargin{p+1},'on')
                    verbose=true;
                    tic
                elseif strcmpi(varargin{p+1},'off')
                    verbose=false;
                else
                    warning('unknown argument for "verbose" parameter (choices are "on" or "off") --> reset to default ("off")')
                end
            case 'lattice_vec'
                if ~isnan(varargin{p+1})
                    if strcmpi(varargin{p+1},'3D')
                        lattice_vec3D=true;
                    elseif strcmpi(varargin{p+1},'2D')
                        lattice_vec2D=true;
                        lattice_vec3D=false;
                    elseif strcmpi(varargin{p+1},'3D_supercell')
                        lattice_vec3D=true;
                        supercell=true;
                    elseif strcmpi(varargin{p+1},'2D_supercell')
                        lattice_vec2D=true;
                        lattice_vec3D=false;
                        supercell=true;
                    else
                        error('unknown argument for "lattice_vec" parameter (choices are "2D" or "3D", "2D_supercell" or "3D_supercell")')
                    end
                end
            case 'bond_radius'
                RC=varargin{p+1};
            case 'smoothness'
                NS=varargin{p+1};
                NB=varargin{p+1};
            case 'lights'
                if strcmpi(varargin{p+1},'on')
                    lights=true;
                elseif strcmpi(varargin{p+1},'off')
                    lights=false;
                else
                    error('unknown argument for "lights" parameter (choices are "on" or "off")')
                end
            case 'style'
                style=varargin{p+1};
            case 'volumetric_data'
                volumetric_data=true;
                Vol3D=varargin{p+1};
            case 'vol_pbc'
                VolPBC=varargin{p+1};
            case 'isovalues'
                isovalues=varargin{p+1};
                isovalues_set=true;
            case 'colormap'
                switch varargin{p+1}
                    case 'parula'
                        clrmap=c_parula;
                    case 'turbo'
                        clrmap=c_turbo;
                    case 'hsv'
                        clrmap=c_hsv;
                    case 'hot'
                        clrmap=c_hot;
                    case 'cool'
                        clrmap=c_cool;
                    case 'spring'
                        clrmap=c_spring;
                    case 'summer'
                        clrmap=c_summer;
                    case 'autumn'
                        clrmap=c_autumn;
                    case 'winter'
                        clrmap=c_winter;
                    case 'gray'
                        clrmap=c_gray;
                    case 'bone'
                        clrmap=c_bone;
                    case 'copper'
                        clrmap=c_copper;
                    case 'pink'
                        clrmap=c_pink;
                    case 'sky'
                        clrmap=c_sky;
                    case 'abyss'
                        clrmap=c_abyss;
                    case 'jet'
                        clrmap=c_jet;
                end
            case 'fullscreen'
                fullscreen=varargin{p+1};
            case 'shadow'
                shadow_atoms=varargin{p+1};
            case 'shadow_cyl_intensity'
                FaceAlphaCyl=varargin{p+1};
            case 'shadow_sph_intensity'
                FaceAlphaSph=varargin{p+1};
            otherwise
                error('unknown optional argument')
        end
    end
end
if volumetric_data&&~isovalues_set
    isovalues=min(Vol3D(:))+[0.10 0.50 0.90]*(max(Vol3D(:))-min(Vol3D(:)));
end

%==================================================================================================================================%
% Check which atoms, if any, must be in a lighter color version (as if they were masked) and store the information in the
% "constraint" field of the POSCAR.
%==================================================================================================================================%
POSCAR.constraint(:)=true;
POSCAR.constraint(shadow_atoms,:)=false;
%==================================================================================================================================%
% Computation of the position of the atoms within the boundary set by XLim, YLim, ZLim
%==================================================================================================================================%
% Get the limit of the supercell
cellLim=[floor(aLim(1)) ceil(aLim(2));floor(bLim(1)) ceil(bLim(2));floor(cLim(1)) ceil(cLim(2))];
% In the event an atom sits on the boundary defined by XLim, YLim and ZLim, it and its periodic copy are shown. This is possible if
% the windows of XLim, YLim and ZLim is slightly increased by a tolerance set by the tolpos variable.
tolpos=1e-3;
aLim=[aLim(1)-tolpos aLim(2)+tolpos];
bLim=[bLim(1)-tolpos bLim(2)+tolpos];
cLim=[cLim(1)-tolpos cLim(2)+tolpos];
% Duplication of the positions of the atoms in the neighboring periodical copies of the unit cell (with one unit cell outside of
% the boundary set by XLim, YLim and ZLim). Doing so "brings back" into the unit cell all the atoms.
POSCAR=subPOSCAR(POSCAR,NaN,'Lim',[aLim;bLim;cLim]);
% Display of the number of atoms that are in the POSCAR structure and the number of atoms actually shown
if verbose
    disp(['Rendering ',num2str(sum(POSCAR.n_chemicals)),' atoms from a ',num2str(sum(POSCAR_init.n_chemicals)),' atoms system'])
end

if volumetric_data
    data=Vol3D;
    data(end+1,:,:)=data(1,:,:);
    data(:,end+1,:)=data(:,1,:);
    data(:,:,end+1)=data(:,:,1);
    SIZE_DATA=size(data)-1;
    for p=1:SIZE_DATA(3)+1
        data_transpose(:,:,p)=data(:,:,p)';
    end
    data=data_transpose;
    % Computation of the surfaces of each isovalues
    for p_iso=1:length(isovalues)
        fv=isosurface(data,isovalues(p_iso));
        fv.vertices=fv.vertices-1;
        fv.vertices(:,1)=fv.vertices(:,1)/SIZE_DATA(1);
        fv.vertices(:,2)=fv.vertices(:,2)/SIZE_DATA(2);
        fv.vertices(:,3)=fv.vertices(:,3)/SIZE_DATA(3);
        % Application of PBC
        if VolPBC
            fv_init=fv;
            for p=floor(aLim(1)):ceil(aLim(2))-1
                for q=floor(bLim(1)):ceil(bLim(2))-1
                    for r=floor(cLim(1)):ceil(cLim(2))-1
                        if ~(p==0&&q==0&&r==0)
                            fv_tmp=fv_init;
                            n_vertices=length(fv.vertices(:,1));
                            fv.vertices=[fv.vertices;fv_tmp.vertices+[p q r]];
                            fv.faces=[fv.faces;fv_tmp.faces+n_vertices];
                        end
                    end
                end
            end
        end
        % Deletion of all the vertices that are beyond the boundaries set by XLim, YLim and ZLim
        k=1;
        rm_idx=[];
        max_count=length(fv.vertices(:,1));
        while k<max_count
            cond_a_minus=fv.vertices(k,1)<aLim(1);
            cond_a_plus=fv.vertices(k,1)>aLim(2);
            cond_b_minus=fv.vertices(k,2)<bLim(1);
            cond_b_plus=fv.vertices(k,2)>bLim(2);
            cond_c_minus=fv.vertices(k,3)<cLim(1);
            cond_c_plus=fv.vertices(k,3)>cLim(2);
            boundary_logical=[cond_a_minus cond_a_plus cond_b_minus cond_b_plus cond_c_minus cond_c_plus];
            if any(boundary_logical)
                rm_idx=[rm_idx k];
            end
            k=k+1;
        end
        disp(rm_idx)
        for p=1:length(fv.vertices(:,1))
            fv.vertices(p,1:3)=fv.vertices(p,1)*POSCAR.vec(1,:)+fv.vertices(p,2)*POSCAR.vec(2,:)+fv.vertices(p,3)*POSCAR.vec(3,:);
        end
        % fv.vertices(rm_idx,:)=[];
        % Storage of the vertices and facets of each isovalues
        vol3Dplot{p_iso}=fv;
    end
end

%==================================================================================================================================%
% Detect atom pairs to be displayed
%==================================================================================================================================%
% Extract useful info from POSCAR structure for efficiency
xyz=POSCAR.positions;
Z=POSCAR.Z;
Natoms=sum(POSCAR.n_chemicals);

% There is no point in showing a single (or no) atom
if Natoms<=1
    error('There is only one or zero atom in the rendering !')
end

% get all combinations of atoms
pairs = nchoosek(1:Natoms,2);
if isempty(pairs)
    warning('No atom pair detected !')
end

% get all distance between pairs, then restrict the list to the distance below a threshold (here the maximum distance in the DBOND
% matrix). This is only a first clean-up of all the possible pairs.
ds=sqrt(sum((xyz(pairs(:,1),:)-xyz(pairs(:,2),:)).^2,2)); 
ks=find(ds<DBOND_MAX)';
% Browsing through the list, check the symbols and keep the pair only if the distance is lower than the one defined in the DBOND
% matrix.
k=1;
kv=1;
ks_n=[];
for p_ks=1:length(ks)
    for pZ=unique(POSCAR.Z)
        for qZ=unique(POSCAR.Z)
            if Z(pairs(ks(p_ks),1))==pZ&&Z(pairs(ks(p_ks),2))==qZ
                if ds(ks(p_ks))<DBOND(pZ,qZ)
                    ks_n(k)=ks(p_ks);
                    k=k+1;
                elseif ((pZ==1&&qZ==8)||(pZ==8&&qZ==1))&&ds(ks(p_ks))<DBOND_vdW_OH_MAX
                    ksv_n(kv)=ks(p_ks);
                    kv=kv+1;
                end
            end
        end
    end
end
if isempty(pairs)
    warning('No atom pair detected below the DBOND thresholds ! Check lattice parameter !')
else
    ks=ks_n;
    if exist('ksv_n','var')
        kv=ksv_n;
    end
end

%==================================================================================================================================%
% Drawing of the spheres and cylinders
%==================================================================================================================================%
ax=[];
ax=newplot(ax);
axes(ax);
set(ax,'Visible','off','DataAspectRatio',[1 1 1])
% draw sphere with adapted radius for each atom of the POSCAR structure
for k = 1:size(xyz,1)
    switch lower(style)
        case {'ballstick','covalent'}
            radii(k)=covrad(POSCAR.Z(k));
            offset=0.5;
        case 'licorice'
            radii(k)=RC;
            offset=0.2;
        case 'vdw'
            radii(k)=vdwrad(POSCAR.Z(k));
            offset=2;
        case 'large'
            radii(k)=2*covrad(POSCAR.Z(k));
            offset=1;
        otherwise 
            warning('unknown style --> ballstick will be used')
    end
    [sx,sy,sz]=sphere(NS);
    sx=xyz(k,1)+radii(k)*sx;
    sy=xyz(k,2)+radii(k)*sy;
    sz=xyz(k,3)+radii(k)*sz;
    if any(~POSCAR.constraint(k,:))
    surface(sx,sy,sz,'FaceColor',atcol(POSCAR.Z(k),:),'EdgeColor','none','FaceLighting','gouraud','FaceAlpha',FaceAlphaSph)
    else
    surface(sx,sy,sz,'FaceColor',atcol(POSCAR.Z(k),:),'EdgeColor','none','FaceLighting','gouraud')
    end
end

% draw cylinders for the pair which index k is included in the restricted list ks
for p_ks=ks
    pos(1,:)=xyz(pairs(p_ks,1),:); % coordinates atom 1
    pos(2,:)=xyz(pairs(p_ks,2),:); % coordinates atom 2
    % bond vector in spherical coordinates
    n=(pos(2,:)-pos(1,:))/norm(pos(2,:)-pos(1,:));
    phi=atan2(n(2),n(1));
    theta=-asin(n(3));
    % bond distance minus sphere radii to get the distance between the surface of the spheres
    bd=ds(p_ks)-radii(pairs(p_ks,1))-radii(pairs(p_ks,2));
    delta_s(1)=radii(pairs(p_ks,1))+bd/2;
    delta_s(2)=radii(pairs(p_ks,2))+bd/2;
    for p=1:2
        % prototype (unitary length) cylinders for bond aligned along the x-axis
        [cylz,cyly,cylx]=cylinder(RC,NB);
        % first half-bond rescaling
        cylx(2,:)=cylx(2,:)*delta_s(p);
        % rotation of the cylinders to match bond vector n and their translation at the location of their respective anchor atom
        for k=1:length(cylx(:))
            cylr=rotz(phi)*roty(theta)*[cylx(k);cyly(k);cylz(k)];
            cylx(k)=cylr(1);
            cyly(k)=cylr(2);
            cylz(k)=cylr(3);
        end
        cylx=pos(p,1)+(-1)^(p+1)*cylx;
        cyly=pos(p,2)+(-1)^(p+1)*cyly;
        cylz=pos(p,3)+(-1)^(p+1)*cylz;
        if any(~POSCAR.constraint(pairs(p_ks,1),:))||any(~POSCAR.constraint(pairs(p_ks,2),:))
            surface(cylx,cyly,cylz,'FaceColor',atcol(POSCAR.Z(pairs(p_ks,p)),:),'EdgeColor','none','FaceLighting','gouraud','FaceAlpha',FaceAlphaCyl)
        else
            surface(cylx,cyly,cylz,'FaceColor',atcol(POSCAR.Z(pairs(p_ks,p)),:),'EdgeColor','none','FaceLighting','gouraud')
        end
    end
end
if exist('ksv_n','var')
    for p_ks=kv
        pos(1,:)=xyz(pairs(p_ks,1),:); % coordinates atom 1
        pos(2,:)=xyz(pairs(p_ks,2),:); % coordinates atom 2
        line([pos(1,1) pos(2,1)],[pos(1,2) pos(2,2)],[pos(1,3) pos(2,3)],'LineStyle','--','color',[0.5 0.5 0.5])
    end
end
%==================================================================================================================================%
% Polishing and finishing
%==================================================================================================================================%
% convert aLim, bLim and cLim to XLim, YLim and ZLim
XLim(1)=[aLim(1) bLim(1) cLim(1)]*POSCAR(1).vec(:,1);
YLim(1)=[aLim(1) bLim(1) cLim(1)]*POSCAR(1).vec(:,2);
ZLim(1)=[aLim(1) bLim(1) cLim(1)]*POSCAR(1).vec(:,3);
XLim(2)=[aLim(2) bLim(2) cLim(2)]*POSCAR(1).vec(:,1);
YLim(2)=[aLim(2) bLim(2) cLim(2)]*POSCAR(1).vec(:,2);
ZLim(2)=[aLim(2) bLim(2) cLim(2)]*POSCAR(1).vec(:,3);
if ~(aLim(1)<=0&&bLim(1)<=0&&cLim(1)<=0&&aLim(2)>=1&&bLim(2)>=1&&cLim(2)>=1)
    lattice_vec3D=false;
end
% There is an offset of 0.2 to 1 Å (depending on the rendering style) in all direction to display the full sphere, even when the 
% atom is on the boundary
xlim([min([min(xyz(:,1)) XLim(1)]) max([max(xyz(:,1)) XLim(2)])]+[-1 1]*offset)
ylim([min([min(xyz(:,2)) YLim(1)]) max([max(xyz(:,2)) YLim(2)])]+[-1 1]*offset)
zlim([min([min(xyz(:,3)) ZLim(1)]) max([max(xyz(:,3)) ZLim(2)])]+[-1 1]*offset)
if ~periodic&&~lattice_vec3D&&~lattice_vec2D
    xlim([min(xyz(:,1)) max(xyz(:,1))]+[-1 1]*offset)
    ylim([min(xyz(:,2)) max(xyz(:,2))]+[-1 1]*offset)
    zlim([min(xyz(:,3)) max(xyz(:,3))]+[-1 1]*offset)
end
% get translation vector to determine the shift of the lattice representation
if supercell
    translation_vec=table2array(combinations(cellLim(1,1):cellLim(1,2)-1,cellLim(2,1):cellLim(2,2)-1,cellLim(3,1):cellLim(3,2)-1));
else
    translation_vec=[0 0 0];
end
% Draw the unit cell if the lattice_vec parameter is set. The procedure is repeated for each cell of the supercell if relevant
if lattice_vec3D
    a=POSCAR.vec(1,:);
    b=POSCAR.vec(2,:);
    c=POSCAR.vec(3,:);
    xl=xlim;
    yl=ylim;
    zl=zlim;
    lattice_vertices_x=[0 a(1);0 b(1);0 c(1);a(1) a(1)+b(1);a(1) a(1)+c(1);b(1) a(1)+b(1);b(1) b(1)+c(1);c(1) a(1)+c(1);c(1) b(1)+c(1);a(1)+b(1) a(1)+b(1)+c(1);a(1)+c(1) a(1)+b(1)+c(1);b(1)+c(1) a(1)+b(1)+c(1)];
    lattice_vertices_y=[0 a(2);0 b(2);0 c(2);a(2) a(2)+b(2);a(2) a(2)+c(2);b(2) a(2)+b(2);b(2) b(2)+c(2);c(2) a(2)+c(2);c(2) b(2)+c(2);a(2)+b(2) a(2)+b(2)+c(2);a(2)+c(2) a(2)+b(2)+c(2);b(2)+c(2) a(2)+b(2)+c(2)];
    lattice_vertices_z=[0 a(3);0 b(3);0 c(3);a(3) a(3)+b(3);a(3) a(3)+c(3);b(3) a(3)+b(3);b(3) b(3)+c(3);c(3) a(3)+c(3);c(3) b(3)+c(3);a(3)+b(3) a(3)+b(3)+c(3);a(3)+c(3) a(3)+b(3)+c(3);b(3)+c(3) a(3)+b(3)+c(3)];	
    for q=1:length(translation_vec(:,1))
        shiftCell=translation_vec(q,1)*a+translation_vec(q,2)*b+translation_vec(q,3)*c;
        for p=1:12
            line(shiftCell(1)+lattice_vertices_x(p,:),shiftCell(2)+lattice_vertices_y(p,:),shiftCell(3)+lattice_vertices_z(p,:),'color',[1 1 1]*0.25,'LineWidth',1,'LineStyle','--')
            xl=[min([lattice_vertices_x(:)+shiftCell(1);xl(1)]) max([lattice_vertices_x(:)+shiftCell(1);xl(2)])];
            yl=[min([lattice_vertices_y(:)+shiftCell(2);yl(1)]) max([lattice_vertices_y(:)+shiftCell(2);yl(2)])];
            zl=[min([lattice_vertices_z(:)+shiftCell(3);zl(1)]) max([lattice_vertices_z(:)+shiftCell(3);zl(2)])];
        end
    end
    line(lattice_vertices_x(1,:),lattice_vertices_y(1,:),lattice_vertices_z(1,:),'color',[0.6350, 0.0780, 0.1840],'LineWidth',1.5)
    line(lattice_vertices_x(2,:),lattice_vertices_y(2,:),lattice_vertices_z(2,:),'color',[0.4660, 0.6740, 0.1880],'LineWidth',1.5)
    line(lattice_vertices_x(3,:),lattice_vertices_y(3,:),lattice_vertices_z(3,:),'color',[0.3010, 0.7450, 0.9330],'LineWidth',1.5)
    xlim([min([lattice_vertices_x(:);xl(1)]) max([lattice_vertices_x(:);xl(2)])])
    ylim([min([lattice_vertices_y(:);yl(1)]) max([lattice_vertices_y(:);yl(2)])])
    zlim([min([lattice_vertices_z(:);zl(1)]) max([lattice_vertices_z(:);zl(2)])])
elseif lattice_vec2D
    a=POSCAR.vec(1,:);
    b=POSCAR.vec(2,:);
    avg_h=mean(POSCAR.positions(:,3));
    lattice_vertices_x=[0 a(1);0 b(1);a(1) a(1)+b(1);b(1) a(1)+b(1)];
    lattice_vertices_y=[0 a(2);0 b(2);a(2) a(2)+b(2);b(2) a(2)+b(2)];
    line(lattice_vertices_x(1,:),lattice_vertices_y(1,:),[avg_h avg_h],'color',[0.6350, 0.0780, 0.1840],'LineWidth',1.5)
    line(lattice_vertices_x(2,:),lattice_vertices_y(2,:),[avg_h avg_h],'color',[0.4660, 0.6740, 0.1880],'LineWidth',1.5)
    for p=3:4
        line(lattice_vertices_x(p,:),lattice_vertices_y(p,:),[avg_h avg_h],'color',[1 1 1]*0.25,'LineWidth',1,'LineStyle','--')
    end
    xl=xlim;
    xlim([min([lattice_vertices_x(:);xl(1)]) max([lattice_vertices_x(:);xl(2)])])
    yl=ylim;
    ylim([min([lattice_vertices_y(:);yl(1)]) max([lattice_vertices_y(:);yl(2)])])
end
% Plot of volumetric data
if volumetric_data
    if length(isovalues)>1
        scol=linspace(0,1,length(isovalues));
        salpha=linspace(0.25,1,length(isovalues));
        sgrad=linspace(0,1,length(clrmap(:,1)));
        colgrad_R=interp1(sgrad,clrmap(:,1),scol);
        colgrad_G=interp1(sgrad,clrmap(:,2),scol);
        colgrad_B=interp1(sgrad,clrmap(:,3),scol);
        colgrad=[colgrad_R' colgrad_G' colgrad_B'];
    else
        salpha=1;
        colgrad=clrmap(end,:);
    end
    for p_iso=1:length(isovalues)
        p2=patch(vol3Dplot{p_iso},'FaceColor',colgrad(p_iso,:),'EdgeColor','none','FaceAlpha',salpha(p_iso));
    end
end

% Add lights
if lights
    cl=camlight(0,0);
end

% Display 3D model using full resolution
fig=gcf;
if fullscreen
    fig.WindowState='maximized';
end

% Set camera direction (and optionally save)
if ~multi_view
    view(default_view_angle+rotate_view_angle)
    if lights
        camlight(cl,"left");
    end
    if save_data
        saveas(gcf,[sv_fn,'.',sv_format])
    end
elseif save_data
    view([0,0]+rotate_view_angle)
    if lights
        camlight(cl,"left");
    end
    saveas(gcf,['a_view.',sv_format])
    view([90,0]+rotate_view_angle)
    if lights
        camlight(cl,"left");
    end
    saveas(gcf,['b_view.',sv_format])
    view([0,90]+rotate_view_angle)
    if lights
        camlight(cl,"left");
    end
    saveas(gcf,['c_view.',sv_format])
    view(default_view_angle+rotate_view_angle)
    if lights
        camlight(cl,"left");
    end
    saveas(gcf,['standard.',sv_format])
else
    view([0,0]+rotate_view_angle)
    if lights
        camlight(cl,"left");
    end
    pause(1)
    view([90,0]+rotate_view_angle)
    if lights
        camlight(cl,"left");
    end
    pause(1)
    view([0,90]+rotate_view_angle)
    if lights
        camlight(cl,"left");
    end
    pause(1)
    view(default_view_angle+rotate_view_angle)
    if lights
        camlight(cl,"left");
    end
end
% get timing of rendering
if verbose
    toc
end

% if output arguments specified in the call to the currently executing function, outputs the axes
if nargout > 0
    axout = ax;
end