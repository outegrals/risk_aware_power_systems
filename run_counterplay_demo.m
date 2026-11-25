%% Consensus, probability-driven deviation, and counterplay
% Run normally. At belief 0.8, operator 1 selects 120 MW; at 0.9 it keeps ERS.
% actualProbability controls the simulated all-operator response event.
% seed makes the realization reproducible; it does not determine the belief.
prediction_config=struct('stageOnly',true,'plotFigures',false,'saveFigures',false);
prediction_config.probability=struct('operator',1,'beliefProbability',0.8, ...
    'actualProbability',0.8,'seed',24);
run(fullfile(fileparts(mfilename('fullpath')),'distributed_risk_aware_nash.m'));
disp(counterplay_result);
