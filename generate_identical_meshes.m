
%% generate_identical_meshes.m
% Generate two-layer meshes with identical topology for different H.
% Only the vertical coordinates change.
%
% N = 2 layers
% L = fixed horizontal length
% H = individual layer height

clear; close all; clc;

%% Parameters

N = 2;
L = 20;

H_values = [0.01, 0.025, 0.05, 0.075, 0.1, 0.25, 0.5, 1];

nx = 250;      % Horizontal subdivisions
ny = 10;       % Vertical subdivisions per layer

% Set this to the directory expected by the main simulation code.
meshRoot = 'D:\MATLAB Output\SM_Multi_Layer_FEM';

%% Construct ONE reference mesh

x = linspace(0,L,nx+1);
yhat = linspace(0,1,ny+1);

[X,Y] = meshgrid(x,yhat);

% Reference nodal coordinates
pRef = [X(:)'; Y(:)'];

nNode = size(pRef,2);

% Node numbering:
% node(i,j) = (i-1)*(ny+1)+j

node = @(i,j) (i-1)*(ny+1)+j;

%% Construct triangular connectivity ONCE

tRef = zeros(3,2*nx*ny);

e = 0;

for i = 1:nx
    for j = 1:ny

        % Four corners of the rectangular element
        nBL = node(i,j);
        nBR = node(i+1,j);
        nTL = node(i,j+1);
        nTR = node(i+1,j+1);

        % First triangle: bottom-left, bottom-right, top-right
        e = e+1;
        tRef(:,e) = [nBL;nBR;nTR];

        % Second triangle: bottom-left, top-right, top-left
        e = e+1;
        tRef(:,e) = [nBL;nTR;nTL];

    end
end

%% Boundary nodes and boundary edges

% Bottom boundary: left to right
bottom_nodes = node(1:nx+1,1);

% Top boundary: left to right
top_nodes = node(1:nx+1,ny+1);

% Consecutive boundary edges
bottom_edges = [bottom_nodes(1:end-1);
                bottom_nodes(2:end)];

top_edges = [top_nodes(1:end-1);
             top_nodes(2:end)];

%% Generate meshes for all H values

for ih = 1:numel(H_values)

    H = H_values(ih);

    fprintf('\nGenerating mesh for H = %.4f\n',H);

    %% Transform reference coordinates

    p1 = pRef;
    p2 = pRef;

    % Lower layer: y in [0,H]
    p1(2,:) = H*pRef(2,:);

    % Upper layer: y in [H,2H]
    p2(2,:) = H*(1+pRef(2,:));

    % Identical connectivity
    t1 = tRef;
    t2 = tRef;

    %% Interface and exterior boundaries

    bottom_p1 = bottom_nodes;
    top_p1 = top_nodes;

    bottom_p2 = bottom_nodes;
    top_p2 = top_nodes;

    bottom_t1 = bottom_edges;
    top_t1 = top_edges;

    bottom_t2 = bottom_edges;
    top_t2 = top_edges;

    %% Check mesh consistency

    assert(isequal(t1,t2), ...
        'Layer connectivity mismatch.');

    assert(isequal(p1(1,:),p2(1,:)), ...
        'Horizontal coordinates do not match.');

    assert(max(abs(p1(2,top_p1)-p2(2,bottom_p2))) < 1e-12, ...
        'Interface coordinates do not match.');

    %% Save mesh files

    saveFolder = fullfile(meshRoot, ...
        sprintf('N=%d',N), ...
        sprintf('L=%g',L), ...
        sprintf('H=%g',H));

    if ~exist(saveFolder,'dir')
        mkdir(saveFolder);
    end

    save(fullfile(saveFolder,'p1_2D.mat'),'p1');
    save(fullfile(saveFolder,'t1_2D.mat'),'t1');

    save(fullfile(saveFolder,'p2_2D.mat'),'p2');
    save(fullfile(saveFolder,'t2_2D.mat'),'t2');

    save(fullfile(saveFolder,'bottom_p1_1D.mat'),'bottom_p1');
    save(fullfile(saveFolder,'bottom_t1_1D.mat'),'bottom_t1');

    save(fullfile(saveFolder,'top_p1_1D.mat'),'top_p1');
    save(fullfile(saveFolder,'top_t1_1D.mat'),'top_t1');

    save(fullfile(saveFolder,'bottom_p2_1D.mat'),'bottom_p2');
    save(fullfile(saveFolder,'bottom_t2_1D.mat'),'bottom_t2');

    save(fullfile(saveFolder,'top_p2_1D.mat'),'top_p2');
    save(fullfile(saveFolder,'top_t2_1D.mat'),'top_t2');

    %% Display mesh

    figure('Color','w');

    subplot(1,2,1);
    triplot(t1',p1(1,:),p1(2,:),'b');
    hold on;
    triplot(t2',p2(1,:),p2(2,:),'r');
    axis equal;
    grid on;
    xlabel('x');
    ylabel('y');
    title(sprintf('Two-layer mesh: H = %g',H));

    subplot(1,2,2);
    plot(p1(1,top_p1),p1(2,top_p1),'bo-');
    hold on;
    plot(p2(1,bottom_p2),p2(2,bottom_p2),'r.-');
    axis equal;
    grid on;
    xlabel('x');
    ylabel('y');
    title('Matching interface nodes');

    %% Print mesh information

    fprintf('Layer 1 nodes: %d\n',size(p1,2));
    fprintf('Layer 2 nodes: %d\n',size(p2,2));
    fprintf('Elements per layer: %d\n',size(t1,2));
    fprintf('Interface nodes: %d\n',numel(top_p1));
    fprintf('Saved in: %s\n',saveFolder);

end

fprintf('\nAll meshes generated successfully.\n');


