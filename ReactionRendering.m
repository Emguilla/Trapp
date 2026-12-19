function frames=ReactionRendering(R_in,aLim,bLim,cLim,varargin)
%==================================================================================================================================%
% ReactionRendering.m:  Render an animated or static 3D model of an atomic structure, with or without the corresponding energy 
%                       profile (v0.4.3.1)
%==================================================================================================================================%
% Version history:
%   version 0.1 (28/08/2025) - Creation
%       author: EYG
%   version 0.1.1 (01/09/2025) - The call to molecule3D.m now happens wo the lights on, to be turned on in this script.
%       contrib: EYG
%   version 0.2 (02/09/2025) - The POSCAR structure input has been replaced by a reaction structure input. However, if there is no
%       author: EYG             POSCAR field in the input structure, the script assumes an array of POSCAR structures. In addition,
%                               the absolute limits of the rendering have been redefined to account for non-orthorombic cells.
%   version 0.3 (03/09/2025) - Add the possibility to render the lattice vector
%       author: EYG
%   version 0.3.1 (10/09/2025) - Add an auto-updating information line information as a sort of progression bar, and also the
%       contrib: EYG                background color of the figure is set to white
%   version 0.3.2 (26/11/2025) - The background is now set to white only when the file is saved. Otherwise, grey background.
%       contrib: EYG
%   version 0.4 (01/07/2026) - The new field "ImDepth" of Reaction structures is taken into account when plotting the energy 
%       author: EYG             profile. The NaN depth are no longer shown as dots, and parent and child images are shown in
%                               different colours
%   version 0.4.1 (28/07/2026) - Add three optional arguments:  
%       contrib: EYG                1) rendering of the structure from 4 viewing angle simultaneously,
%                                   2) Setting energy limits for the graph, 
%                                   3) define delay time between frame of the gif if 'save_data' is true.
%   version 0.4.2 (08/09/2026) - Uniformisation of the number of significant digits in energy plots using the newly added 
%       contrib: EYG                "uniform_digits_tick" function. In addition, there is an additional optional argument to decide
%                                   whether the reaction coordinate values should be displayed.
%   version 0.4.3 (25/11/2026) - Add an optional argument to display the figure in fullscreen.
%       contrib: EYG
%   version 0.4.3.1 (19/12/2026) - Bug fix on the default size of the figure wrt inclusion or not the energy profile in the figure.
%       contrib: EYG
%==================================================================================================================================%
% args:
%   R_in:               Array of reaction structures (or POSCAR structures)
%   aLim, bLim, cLim:   Limits of the structure (in direct coordinates) along the a, b and c vectors
%   opt. args:          'save_data', followed by the playing direction of the GIF. Possible choices are 'Fwd', 'Bwd', 'Round' or 
%                           'Infinite'.
%                           (default: nothing is saved)
%                       'static', followed by true or false to request a static rendering.
%                           (default: false)
%                       'rotate_view_angle', followed by a vector [theta,phi] to rotate the camera from its default direction.
%                           (default: the model is shown from the spherical coordinates [19.5,9])
%                       Note: in that case, the reaction structure at the last position of the array must concern a single 
%                               configuration.
%                       'lattice_vec', followed by either "2D" or "3D" to specify the type of lattice vector to be displayed.
%                       'quad_view', followed by true or false to determine whether or not the structure should be displayed from 4
%                           different viewing angles.
%                       'ylim', followed by a 2-elements array providing the limit of the graph along the y-axis.
%                       'delay_time', followed by the delay time between two frames of the gif.
%                           (default: 0.05)
%                       'x_axis_units', followed true or false to specify whether the reaction coordinates values should be shown.
%                           (default: true)
%                       'fullscreen', followed by true or false to specify whether the figure should be displayed fullscreen
%                           (default: false)
%==================================================================================================================================%

% set default parameters
EnergyProfile=true;
x_axis_units=true;
save_data=false;
quadview=false;
gif_direction='infinite';
lcolor=colororder;
static=false;
rotate_view_angle=[0 0];
default_view_angle=[19.5 9];
lattice_vec=NaN;
ELim_set=false;
delay_time=0.05;
fullscreen=false;
% Reading of the optional argument
if exist('varargin','var')
    for p=1:2:length(varargin)
        switch lower(varargin{p})
            case 'save_data'
                save_data=true;
                gif_direction=varargin{p+1};
            case 'static'
                static=true;
                idxTS=varargin{p+1};
            case 'quadview'
                quadview=varargin{p+1};
            case 'rotate_view_angle'
                default_view_angle=[0 0];
                rotate_view_angle=varargin{p+1};
            case 'lattice_vec'
                lattice_vec=varargin{p+1};
            case 'ylim'
                ELim_set=true;
                ELim=varargin{p+1};
            case 'delay_time'
                delay_time=varargin{p+1};
            case 'x_axis_units'
                x_axis_units=varargin{p+1};
            case 'fullscreen'
                fullscreen=varargin{p+1};
        end
    end
end
fig=figure;
if save_data
    fig.Color=[1 1 1];
end
if fullscreen
    fig.WindowState='maximized';
end


if ~isfield(R_in,'POSCAR')
    POSCARs=R_in;
    EnergyProfile=false;
    n_images=length(POSCARs);
else
    fig.Position=[200 120 1200 425];
    POSCARs=R_in(end).CONTCAR;
    E0=R_in(1).energies(1,end);
    n_images=length(R_in(end).POSCAR);
    n_dataset=length(R_in)-1;
    % plot the static part of the energy profile only once at the beginning
    subplot(2,4,[3 4 7 8]);
    plot(R_in(1).reaction_coordinates(:,end)',R_in(1).energies(:,end)'-E0,'-','LineWidth',2)
    hold on
    for q=1:length(R_in.POSCAR)
        if ~isnan(R_in(1).ImDepth(q))
            plot(R_in(1).reaction_coordinates(q,end)',R_in(1).energies(q,end)'-E0,'.','MarkerFaceColor',lcolor(R_in(1).ImDepth(q)+2,:),'MarkerEdgeColor',lcolor(R_in(1).ImDepth(q)+2,:),'MarkerSize',16)
        end
    end
    box on
    grid on
    for p=2:n_dataset
        for q=1:length(R_in.POSCAR)
            if ~isnan(R_in(p).ImDepth(q))
                plot(R_in(p).reaction_coordinates(q,end)',R_in(p).energies(q,end)'-E0,'.','MarkerFaceColor',lcolor(R_in(p).ImDepth(q)+2,:),'MarkerEdgeColor',lcolor(R_in(p).ImDepth(q)+2,:),'MarkerSize',16)
            end
        end
    end
    xlabel('Reaction coordinate')
    ylabel('Energy (eV)')
    set(gca,'fontsize',12,'fontname','cambria math')
    xticks(linspace(R_in(1).reaction_coordinates(1,end),R_in(1).reaction_coordinates(end,end),11))
    if ~x_axis_units
        xticklabels({'Reactants','','','','','','','','','','Products'})
        set(gca,'XTickLabelRotation',0);
    end
    if ELim_set
        ylim(ELim)
    end
    if ~static
        moving_pt=plot(R_in(end).reaction_coordinates(1,end),R_in(end).energies(1,end)-E0,'.','MarkerSize',32,'color',lcolor(6,:));
    else
        plot(R_in.reaction_coordinates(idxTS,end),R_in.energies(idxTS,end)-E0,'.','MarkerSize',20,'MarkerFaceColor',lcolor(3,:),'MarkerEdgeColor',lcolor(3,:))
    end
    xlim([R_in(1).reaction_coordinates(1,end),R_in(1).reaction_coordinates(end,end)])
    ax=gca;
    uniform_digits_ticks(ax,'y')
end

% convert aLim, bLim and cLim to XLim, YLim and ZLim
XLim(1)=[aLim(1) bLim(1) cLim(1)]*POSCARs(1).vec(:,1);
YLim(1)=[aLim(1) bLim(1) cLim(1)]*POSCARs(1).vec(:,2);
ZLim(1)=[aLim(1) bLim(1) cLim(1)]*POSCARs(1).vec(:,3);
XLim(2)=[aLim(2) bLim(2) cLim(2)]*POSCARs(1).vec(:,1);
YLim(2)=[aLim(2) bLim(2) cLim(2)]*POSCARs(1).vec(:,2);
ZLim(2)=[aLim(2) bLim(2) cLim(2)]*POSCARs(1).vec(:,3);
% find the absolute limits of the rendering across all POSCARs structure to avoid resizing between frames
xl=XLim;
yl=YLim;
zl=ZLim;
for p=1:n_images
    xyz=POSCARs(p).positions;
    xyz(find(~prod((POSCARs(p).xred>[aLim(1) bLim(1) cLim(1)]).*(POSCARs(p).xred<[aLim(2) bLim(2) cLim(2)]),2)),:)=NaN;
    xl=[min([xl(1) min(xyz(:,1))]) max([xl(2) max(xyz(:,1))])];
    yl=[min([yl(1) min(xyz(:,2))]) max([yl(2) max(xyz(:,2))])];
    zl=[min([zl(1) min(xyz(:,3))]) max([zl(2) max(xyz(:,3))])];
end
CartLim=[xl;yl;zl]+[-0.5 0.5];
% Rendering of the frame(s)
view_ang(1,:)=default_view_angle+rotate_view_angle;
view_ang(2:4,:)=[0 0; 0 90; 90 0];
if static
    if EnergyProfile
        if ~quadview
            subplot(2,4,[1 2 5 6]);
            molecule3D(R_in(end).XDATCAR(idxTS,end),aLim,bLim,cLim,'rotate_view_angle',default_view_angle+rotate_view_angle)
        else
            for q=1:4
                subplot(2,4,q);
                molecule3D(R_in(end).XDATCAR(idxTS,end),aLim,bLim,cLim,'rotate_view_angle',view_ang(q,:))
            end
        end
    else
        error(sprintf(['The static option is only meant to display an energy profile along with a 3D rendering of the model.\n...' ...
            'If you want a simple rendering of the model, please use molecule3D instead.']))
    end
else
    nbytes = fprintf('Rendering model 0 out of %d', n_images);
    for p=1:n_images
        fprintf(repmat('\b',1,nbytes))
        nbytes = fprintf('Rendering model %d out of %d\n', p, n_images);
        if ~quadview
            if EnergyProfile
                subplot(2,4,[1 2 5 6]);
            end
            molecule3D(POSCARs(p),aLim,bLim,cLim,'lights','off','rotate_view_angle',default_view_angle+rotate_view_angle,'lattice_vec',lattice_vec)
            % Add lights
            cl=camlight(0,0);
            % use the absolute limits of the rendering
            xlim(CartLim(1,:))
            ylim(CartLim(2,:))
            zlim(CartLim(3,:))
        else
            idx_q=[1 2 5 6];
            for q=1:4
                if EnergyProfile
                    subplot(2,4,idx_q(q));
                else
                    subplot(2,2,q);
                end
                molecule3D(POSCARs(p),aLim,bLim,cLim,'lights','off','rotate_view_angle',view_ang(q,:),'lattice_vec',lattice_vec)
                % Add lights
                cl=camlight(0,0);
                % use the absolute limits of the rendering
                xlim(CartLim(1,:))
                ylim(CartLim(2,:))
                zlim(CartLim(3,:))
            end
        end
        % only the "moving_pt" graphical object is updated, to track the energy of the 3D model currently rendered
        if EnergyProfile
            subplot(2,4,[3 4 7 8]);
            set(moving_pt, 'XData', R_in(end).reaction_coordinates(p,end), 'YData', R_in(end).energies(p,end)-E0);
        end
        % save current figure as a frame in a frame array
        M(p)=getframe(gcf);
    end
    if save_data
        % conversion of the frames into a GIF file
        frames2gif(M,'ReactionRendering',gif_direction,delay_time)
    end
end
% optionnally, the frames are set as the output of the function
if nargout > 0
    frames=M;
end
end
