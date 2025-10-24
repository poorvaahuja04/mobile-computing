% heed_simple.m
% Simple HEED-like clustering simulation for wireless sensor networks
% Usage: run this file in MATLAB. Adjust parameters below.

clear; close all; clc;

% ---------------- PARAMETERS ----------------
numNodes = 100;           % number of sensor nodes
fieldDim = [0 100 0 100]; % [xmin xmax ymin ymax]
maxEnergy = 1.0;          % normalized max energy (J)
initEnergyMean = 0.9;     % mean initial energy fraction
Cprob = 0.05;             % initial CH probability (CH_prob)
maxIter = 10;             % max iterations for CH selection per round
rounds = 1;               % how many clustering rounds to run (1 is demo)
% --------------------------------------------

% initialize node positions and energies
rng(1); % for reproducibility
x = (fieldDim(2)-fieldDim(1)).*rand(numNodes,1) + fieldDim(1);
y = (fieldDim(4)-fieldDim(3)).*rand(numNodes,1) + fieldDim(3);
energy = maxEnergy * (0.5 + 0.5*rand(numNodes,1)) * initEnergyMean; % vary a bit

% Pre-allocate
isCH = false(numNodes,1);
finalCH = false(numNodes,1);
clusterHeadId = zeros(numNodes,1);

figure('Color','w','Position',[200 200 700 600]);

for r = 1:rounds
    % Reset CH flags at start of round
    isCH(:) = false;
    finalCH(:) = false;
    clusterHeadId(:) = 0;
    
    % Initial CH probability based on residual energy:
    % p_i = Cprob * (E_residual / E_max)
    p = Cprob * (energy / maxEnergy);
    % Ensure probabilities in [0,1]
    p = min(max(p,0),1);
    
    % Iterative CH selection
    % Each node may declare itself tentative CH with prob p_i; then repeats
    % until CH set stable or maxIter reached. Use "secondary metric" as average
    % distance to nearest tentative CH (prefer nodes that minimize intra-cluster cost).
    tentative = false(numNodes,1);
    for it = 1:maxIter
        % Nodes that are already final CH stay final.
        undecided = ~finalCH;
        
        % Tentative declaration: a random test based on p (only for undecided)
        trials = rand(numNodes,1) < p;
        tentative(undecided) = trials(undecided);
        
        % Compute secondary metric (intra-cluster communication cost)
        % For each tentative CH, compute "cost" = average distance to nearby nodes
        % If a tentative CH has high cost relative to neighbors, it may not become final.
        % Here we compute a simple relative cost and select best among neighbors within a radius.
        % (This is a simplified HEED secondary phase.)
        % We'll mark tentative CHs as final if they don't have a better tentative neighbor.
        tentativeIds = find(tentative);
        newlyFinal = false(numNodes,1);
        for idx = 1:length(tentativeIds)
            i = tentativeIds(idx);
            % search neighborhood
            distToTentatives = sqrt((x(tentativeIds)-x(i)).^2 + (y(tentativeIds)-y(i)).^2);
            % compute cost: mean distance to all nodes (proxy)
            cost_i = mean(sqrt((x - x(i)).^2 + (y - y(i)).^2));
            % compare with others in tentative set that are within a certain neighborhood
            neighMask = distToTentatives < 20; % radius threshold (tunable)
            competitors = tentativeIds(neighMask);
            better = false;
            for c = competitors'
                if c == i, continue; end
                cost_c = mean(sqrt((x - x(c)).^2 + (y - y(c)).^2));
                % prefer node with higher residual energy first; tie-breaker: lower cost
                if energy(c) > energy(i) || (abs(energy(c)-energy(i))<1e-6 && cost_c < cost_i)
                    better = true; break;
                end
            end
            if ~better
                newlyFinal(i) = true;
            end
        end
        
        % update final CHs
        finalCH = finalCH | newlyFinal;
        
        % if stable (no change in finalCH), break
        if it>1 && all(prevFinalCH == finalCH)
            break;
        end
        prevFinalCH = finalCH;
        
        % Optionally: increase p slightly for remaining undecided nodes (as in HEED)
        undecidedCount = sum(~finalCH);
        if undecidedCount>0
            p(~finalCH) = min(1, p(~finalCH) * 1.2); % increase probability
        end
    end % iterative CH selection
    
    % If no final CH chosen (rare), force top few by energy
    if sum(finalCH)==0
        [~,ord] = sort(energy,'descend');
        finalCH(ord(1:ceil(numNodes*Cprob))) = true;
    end
    
    % Assign final CH ids
    chIndices = find(finalCH);
    numCH = length(chIndices);
    fprintf('Round %d: Selected %d cluster heads.\n', r, numCH);
    
    % Each node associates with nearest CH (single-hop to CH)
    for i = 1:numNodes
        if finalCH(i)
            clusterHeadId(i) = i; % CH joins itself
            isCH(i) = true;
        else
            distsToCHs = sqrt((x(chIndices)-x(i)).^2 + (y(chIndices)-y(i)).^2);
            [~, idxMin] = min(distsToCHs);
            clusterHeadId(i) = chIndices(idxMin);
        end
    end
    
    % Plot nodes and clusters
    clf;
    hold on; grid on; box on;
    title(sprintf('HEED Clustering Round %d — CHs: %d', r, numCH));
    % plot nodes colored by cluster
    colors = lines(max(1,numCH));
    for k = 1:numCH
        members = find(clusterHeadId==chIndices(k));
        plot(x(members), y(members), 'o', 'MarkerSize',7, 'MarkerFaceColor', colors(mod(k-1,size(colors,1))+1,:), 'MarkerEdgeColor','k');
    end
    % plot CHs larger
    plot(x(chIndices), y(chIndices), 's', 'MarkerSize',12, 'MarkerFaceColor','y','MarkerEdgeColor','k','LineWidth',1.5);
    xlabel('X'); ylabel('Y');
    legend('cluster members','CHs');
    axis([fieldDim(1) fieldDim(2) fieldDim(3) fieldDim(4)]);
    drawnow;
    
    % (Optional) update energies for simulation: nodes expend energy sending to CH
    % For demo, deduct small energy proportional to distance to CH
    for i = 1:numNodes
        if ~finalCH(i)
            d = sqrt((x(i)-x(clusterHeadId(i))).^2 + (y(i)-y(clusterHeadId(i))).^2);
            energy(i) = max(0, energy(i) - 0.0005*d); % tx cost (toy model)
        else
            % CH consumes more energy to receive/aggregate and forward
            energy(i) = max(0, energy(i) - 0.001);
        end
    end
    
    pause(0.5); % visual pause for plot
end

% Final summary
fprintf('Clustering finished. Number of CHs: %d\n', sum(finalCH));
