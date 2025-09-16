package src.projects.MutationAnalysis;

import java.util.ArrayList;

import src.lib.ioInterfaces.Log_Buffer;

/**
 * 
 * @author alirezak
 * @version 1.0
 *
 */
public class ExportSNPidsParallel {

	private static final String EXTENTION = ".snp_ids.txt";

	private ExportSNPidsParallel (){};
	
	private static Log_Buffer LB;

	
	public static void importLibrarys(Log_Buffer lob, String psqlFile, String database, ArrayList <String> libNames, String outPath,
			int threadNum){
		
		LB = lob;
		ExportSNPidsPerLibraryThreaded[] isnp = new ExportSNPidsPerLibraryThreaded[threadNum];
		Thread[] isnpThreads = new Thread[threadNum];
		for (int t = 0; t < threadNum; t++) {
			isnp [t] = new ExportSNPidsPerLibraryThreaded(LB, psqlFile, database, t);
			isnpThreads[t] = new Thread(isnp [t]);
			isnpThreads[t].start();
		}

		int i = 0;
		for (String lib:libNames) {
			while (true){
				i = findAvailableThread(isnp);
				if (i >= 0){
					break;
				}
				try {
					// ESCA-JAVA0087: sleep is valid when waiting for other threads.
					//LB.debug("no available thread found");
					Thread.sleep(100);
				} catch (InterruptedException e) {
					LB.debug("Something went wrong in sleep");
				}
			}
			//LB.debug("assigning lib " +  lib + " to thread " + i);
			isnp[i].assignLibraryImport(lib, outPath + "/" + lib + EXTENTION);
			//LB.debug("assigning lib " +  lib + " to thread " + i + " done");
		}	
		LB.debug("** libraries were all assigned");

		for (int t = 0; t < threadNum; t++) {
			if (isnp[t].isAvailable()){
				//LB.debug("*** termiating " + t);
				isnp[t].setDone();
			}
		}
		LB.debug("*** ideal threads terminated");

		while (!availableAll(isnp)){
			//LB.debug("waiting for threads to finish");
			try {
				// ESCA-JAVA0087: sleep is valid when waiting for other threads.
				Thread.sleep(3000);
			} catch (InterruptedException ie) {
				LB.debug("Something went wrong in sleep");
			}

		}
		for (int t = 0; t < threadNum; t++) {
			isnp[i].setDone();
		}
		LB.debug("all threads finish");
	}

	private static boolean availableAll(ExportSNPidsPerLibraryThreaded[] isnp) {
		for (ExportSNPidsPerLibraryThreaded s: isnp){
			if (!s.isAvailable()){
				return false;
			}
		}
		return true;
	}

	private static int findAvailableThread(ExportSNPidsPerLibraryThreaded[] isnp) {
		for (int i=0; i<isnp.length; i++){
			if (isnp[i].isAvailable()){
				return i;
			}
		}
		return -1;
	}
	
	
}
