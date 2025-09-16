package src.projects.MutationAnalysis.Utils;

/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class AlignClusterRecord {
	public AlignClusterRecord(int s, int sp, int g, int r, int st, int w, int ns, int nd, int so, int spo, int go, int ro, int sto, int wo, int nso, int ndo){
		
		somatic = s;
		somaticPutative = sp;
		germline = g;
		RNAedits = r;
		strong = st;
		weak = w;
		notseen = ns;
		nodata = nd;
		
		somaticObs = so;
		somaticPutativeObs = spo;
		germlineObs = go;
		RNAeditsObs = ro;
		strongObs = sto;
		weakObs = wo;
		notseenObs = nso;
		nodataObs = ndo;

	}
	
	// ESCA-JAVA0098:
	public int somaticObs; //number of times the variations observed as somatic in the target samples.
	public int somaticPutativeObs;
	public int germlineObs;
	public int RNAeditsObs;
	public int strongObs;
	public int weakObs;
	public int notseenObs;
	public int nodataObs;
	
	public int somatic; //number of somatic snv's in the cluster of snv's
	public int somaticPutative; 
	public int germline;
	public int RNAedits;
	public int strong;
	public int weak;
	public int notseen;
	public int nodata;

	public String toString(){
		return "Somatic:" + somatic + ", Somatic_obs:" + somaticObs +
				"--Somatic_putative:" + somaticPutative + ", Somatic_putative_obs:" + somaticPutativeObs +
				"--Germline:" + germline + ", Germline_obs:" + germlineObs +
				"--RNA_edit:" + RNAedits + ", RNA_edit_obs:" + RNAeditsObs+ 
				"--Seen_strong:" + strong + ", Seen_strong_obs:" + strongObs +
				"--Seen_weakly:" + weak + ", Seen_weakly_obs:" + weakObs +
				"--Not_seen:" + notseen + ", Notseen_obs:" + notseenObs +
				"--No_data:" + nodata + ", Nodata_obs:" + nodataObs;
	}
}

