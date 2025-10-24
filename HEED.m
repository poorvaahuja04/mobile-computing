clear;

NodeNums = 100;          % number of nodes
fieldDim = [0 100 0 100]; % simulation area
x = (fieldDim(2)-fieldDim(1)).*rand(NodeNums,1) + fieldDim(1);
y = (fieldDim(4)-fieldDim(3)).*rand(NodeNums,1) + fieldDim(3);

Extra = 0;  
AreaR = 100*100 ;   
Bx=50; By=50; % Base station

MaxInteral = 50; % number of rounds

for i=1:1:NodeNums-Extra
    Node.x(i)=x(i);
    Node.y(i)=y(i);
end

% Energy model params
InitEn=0.5;
Tr=25;  
Elec=50 * 10^(-9); 
Eamp=0.0013*10^(-12);
MaxEn=InitEn*2; 
Efusion= 5 * 10^(-9);

% Data sizes
DataKbit = 100 * 8;
BroadcastKbit = 25 * 8 *2;
DataHeader = 25 * 8;

TDMA=5; 
Cprob=0.05;  
Pmin = 1e-4;

NON_CH=0; TENTATIVE_CH=1; FINAL_CH=2; 

ClusterHeadNum=zeros(1,MaxInteral); 
A=zeros(1,MaxInteral);  
iteration=zeros(1,MaxInteral);

Node.IsClusterHeads=zeros(1,NodeNums); 
Node.IsCovered=zeros(1,NodeNums);      
Node.IsCoveredByFinal=zeros(1,NodeNums);

Node.c=zeros(1,NodeNums);              
Node.chcost=zeros(1,NodeNums);         
Node.d=zeros(1,NodeNums);              
Node.EnNode=zeros(1,NodeNums)+InitEn; 

Node_Energy = zeros(MaxInteral,NodeNums);
Node.StateNode=ones(1,NodeNums);      
Node.Nbr=zeros(NodeNums,NodeNums);     
Node.NumNbr=zeros(1,NodeNums);         

Node.CHprob=zeros(1,NodeNums)+Cprob;  

AliveNode=zeros(1,MaxInteral);

% ================= MAIN LOOP ==================
for Rounds = 1:MaxInteral   
      
    % Setup phase
    Node.CHprob=max(Cprob.*((Node.EnNode)./MaxEn), Pmin); 
    Node.InitCHprob=Node.CHprob; 
    Node.IsCovered=zeros(1,NodeNums);   
    Node.IsCoveredByFinal=zeros(1,NodeNums);
    Node.IsClusterHeads=zeros(1,NodeNums); 
    Node.c=zeros(1,NodeNums);
    
    % update alive nodes
    for i =1:NodeNums  
       if Node.StateNode(i)==1
           AliveNode(Rounds)=AliveNode(Rounds)+1;
           Node_Energy(Rounds,i) = Node.EnNode(i);
       end
    end
    
    % Example: CH election (very simplified HEED)
    for i=1:NodeNums
        if Node.StateNode(i)==1
            if rand < Node.CHprob(i)
                Node.IsClusterHeads(i)=FINAL_CH;
                ClusterHeadNum(Rounds)=ClusterHeadNum(Rounds)+1;
                % energy consumption for broadcasting
                dist=Tr^2;
                Node.EnNode(i)=Node.EnNode(i)-EnTran(Elec,Eamp,BroadcastKbit,dist);
                if Node.EnNode(i)<=0
                    Node.EnNode(i)=0;
                    Node.StateNode(i)=0;
                end
            end
        end
    end
    
    % coverage metric
    A(Rounds) = coverage(Node);
end

% ================= RESULTS ==================
figure;
subplot(2,1,1);
plot(1:MaxInteral, AliveNode,'b-o','LineWidth',1.5);
xlabel('Rounds'); ylabel('Alive Nodes'); grid on;

subplot(2,1,2);
plot(1:MaxInteral, ClusterHeadNum,'r-s','LineWidth',1.5);
xlabel('Rounds'); ylabel('Cluster Heads'); grid on;

% ================= FUNCTIONS ==================
function E = EnTran(Eelec, Eamp, k, d)
    E = Eelec * k + Eamp * k * d; 
end

function E = EnRec(Eelec, k)
    E = Eelec * k;
end

function cov = coverage(Node)
    cov = sum(Node.StateNode) / length(Node.StateNode);
end
