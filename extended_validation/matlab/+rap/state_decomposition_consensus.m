function result=state_decomposition_consensus(initial,adjacency,epsilon,rounds,seed,options)
%STATE_DECOMPOSITION_CONSENSUS MATLAB port of supplied sim.py sd_dt.
% Only transmittedHistory is shared. Hidden states and first-round weights in
% this result are simulator diagnostics, NOT a node's view or network payload.
% Privacy requires an honest neighbor and confidential first-weight exchange.
arguments
 initial (:,1) double {mustBeFinite}
 adjacency (:,:) double {mustBeFinite,mustBeNonnegative}
 epsilon (1,1) double {mustBePositive,mustBeFinite}
 rounds (1,1) double {mustBeInteger,mustBePositive}
 seed (1,1) double {mustBeInteger,mustBeNonnegative}=4
 options struct=struct()
end
m=numel(initial);
assert(isequal(size(adjacency),[m m])&&norm(adjacency-adjacency','fro')<1e-12&&all(diag(adjacency)==0), ...
 'rap:graph','Graph must be undirected with zero diagonal.');
assert(max(conncomp(graph(adjacency)))==1,'rap:graph','Graph must be connected.');
r=RandStream('mt19937ar','Seed',seed);
first=triu((-3+6*rand(r,m)).*(adjacency>0),1);first=first+first';
firstInternal=-3+6*rand(r,m,1);internal=.5+rand(r,m,1);shared=initial-10+20*rand(r,m,1);
if isfield(options,'firstWeights'),first=options.firstWeights;end
if isfield(options,'firstInternal'),firstInternal=options.firstInternal;end
if isfield(options,'internal'),internal=options.internal;end
if isfield(options,'transmittedInitial'),shared=options.transmittedInitial;end
firstInternal=firstInternal(:);internal=internal(:);shared=shared(:);
assert(isequal(size(first),[m m])&&all(isfinite(first),'all')&&norm(first-first','fro')<1e-12&&all(first(adjacency==0)==0), ...
 'rap:firstWeights','Initial weights must be finite, symmetric, and supported on the graph.');
assert(numel(firstInternal)==m&&numel(internal)==m&&numel(shared)==m&&all(isfinite([firstInternal;internal;shared]))&&all(internal>0), ...
 'rap:privateState','Invalid local state or internal weights.');
assert(all(epsilon*(sum(adjacency,2)+internal)<1),'rap:gain','Gain violates the augmented-graph bound.');
hidden=2*initial-shared;
P=zeros(m,rounds+1);H=P;P(:,1)=shared;H(:,1)=hidden;
for k=1:rounds
 if k==1,A=first;b=firstInternal;else,A=adjacency;b=internal;end
 flow=A*shared-sum(A,2).*shared;
 nextShared=shared+epsilon*(flow+b.*(hidden-shared));
 hidden=hidden+epsilon*b.*(shared-hidden);shared=nextShared;
 P(:,k+1)=shared;H(:,k+1)=hidden;
end
result=struct('transmittedHistory',P,'hiddenHistory',H,'transmittedFinal',shared, ...
 'hiddenFinal',hidden,'firstWeights',first,'firstInternal',firstInternal, ...
 'internal',internal,'transmittedInitial',P(:,1), ...
 'massResidual',max(abs(sum(P+H,1)-2*sum(initial))), ...
 'simulationAverageError',max(abs([shared;hidden]-mean(initial))));
end
