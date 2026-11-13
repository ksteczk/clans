package clans.headless;

import clans.algorithms.fruchtermanreingold.ClusterMethods;
import clans.algorithms.fruchtermanreingold.FruchtermanReingoldEngine;
import clans.model.ClusterData;

public class ClusteringWithoutGui {

	public ClusterData data=null;
    public computethread mythread=new computethread(this);

	public ClusteringWithoutGui(ClusterData data){
        this.data=data;
        this.data.nographics = true;
        
        this.setup_cutoffs();
	}
	
	public void setup_cutoffs() {
		data.pvalue_threshold = data.pval;
        data.mineval = data.eval;
        
        if (data.scval >= 0) {//in that case use a score cutoff
            data.pvalue_threshold = data.scval;
            data.usescval = true;
        } else {
            data.usescval = false;
        }
        
        data.compute_attraction_values();
	}

    public class computethread extends java.lang.Thread{
        //--------------------------------------------------------------------------
        //------------------------THREADS-------------------------------------------
        //--------------------------------------------------------------------------

        public computethread(ClusteringWithoutGui parent){
            this.parent=parent;
            this.stop=false;
            this.didrun=false;
        }

        public boolean stop=true;
        boolean didrun=false;
        float tmpcool=1;
        ClusteringWithoutGui parent;

        @Override
        public void run(){
            this.didrun=true;
            data.roundsCompleted=0;
            boolean gpuRequested = (data.frEngine != null)
                    ? data.frEngine.isUseGpu()
                    : FruchtermanReingoldEngine.useGpuDefault;
            if (gpuRequested && data.hasRoundsLimit() && data.getRoundsLimit() > 0 && !data.save_intermediate_results) {
                int batchRounds = computeMaxCoolingRounds(data.getRoundsLimit(), data.currcool, data.cooling);
                ClusterMethods.iterateRounds(data, batchRounds, false);
                data.roundsCompleted = batchRounds;
                data.posarr = data.positions;
                stop = true;
                synchronized (parent) {
                    parent.notify();
                }
                return;
            }
            while (stop==false){
                data.rounds++;
                boolean limitReached = false;
				if (data.hasRoundsLimit()) {
                    data.roundsCompleted++;
                  
					if (data.roundsCompleted >= data.getRoundsLimit()) {
                        limitReached = true;
                    }
                }

                ClusterMethods.iterateOneRound(data, false);
                
                data.posarr=data.positions;
                tmpcool=(((float)((int)(data.currcool*100000)))/100000);
                if(tmpcool<=1e-5){
                    limitReached = true;
                }
                if (limitReached) {
                    stop=true;
                    synchronized(parent){
                        parent.notify();
                    }
                }
            }
        }

        private int computeMaxCoolingRounds(int limit, double startCool, double cooling) {
            if (cooling >= 1.0 || cooling <= 0.0 || startCool <= 0.0) {
                return limit;
            }
            double c = startCool;
            for (int r = 1; r <= limit; r++) {
                c *= cooling;
                float tmp = (((float) ((int) (c * 100000))) / 100000);
                if (tmp <= 1e-5f) {
                    return r;
                }
            }
            return limit;
        }

    }

    public void initialize(){
    	data.initialize();
    	setup_cutoffs();
    }

    public void startstopthread(){
        //does the iteration and the stop for a thread
        if(mythread.didrun==false || mythread.stop==true){//if this thread was never started or stopped
            //String tmpstr="";
            if(data.movements==null){
                System.err.println("WARNING: No data currently available; please load some data!");
                return;
            }
            mythread.stop=true;
            mythread=new computethread(this);
            mythread.start();
        }else{//if this thread is running
            mythread.stop=true;
            //is unavailable until the thread has stopped running
            //the thread then sets the text to "resume" and re-enables the button.
        }
    }//end startstopthread
}