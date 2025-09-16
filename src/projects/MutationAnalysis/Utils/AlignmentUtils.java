package src.projects.MutationAnalysis.Utils;


import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;


import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.AnnotationDatabase.libs.PsqlAnnotationRetrieve;
import src.projects.MutationAnalysis.BAMBrowser;
import src.projects.MutationAnalysis.TumorControlAlignmentProcess;
import src.projects.MutationAnalysis.objects.AnnotatedVariation;
import src.projects.MutationAnalysis.objects.AnnotationSummary;
import src.projects.MutationAnalysis.objects.VERIFICATION_TYPE;
import src.projects.MutationAnalysis.objects.VHDBAnnotationRecrod;
import src.projects.MutationAnalysis.objects.VariationAlignmentRecord;
import src.projects.MutationAnalysis.objects.VariationInLibraryRecord;
import src.projects.MutationAnalysis.objects.VariationObsRecord;
import src.projects.MutationAnalysis.objects.VariationObservationRecord;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.VariationDButils;
import src.projects.VariationDatabase.objects.LibraryInfo;
import src.projects.VariationDatabase.objects.VariationRecord;


/**
 * a set of utilities for retrieving and processing the alignment profiles
 * @author alirezak
 * @version 1.0
 */


public class AlignmentUtils {
	private static final int MIN_COVERAGE = 10;
	private static final int MAX_TRANSCRIPT_LIBRARIES = 50;
	private static final double TUMOR_COUNTROL_VAROBS_RATIO = 0.3;
	private static PSQLutils psqlVarDB = null;
	private static PSQLutils psqlAnnotDB = null;
	private static Log_Buffer LB;
	private AlignmentUtils(){}
	private static PsqlAnnotationRetrieve psqlar;

	private static HashMap <String, HashSet <String> >tumorControlPairs = null;
	private static HashMap <String, HashSet <String> >tumorTumorPairs = null;
	private static HashMap <String, LibraryInfo> libraryInformation = null;
	private static HashMap <String, Tuple <String, String>> bamFileLocation = null;
	private static HashMap <String, BAMBrowser> bamBrowsers= null;
	private static final String TAB_STRING = "        ";
	
	public static void setLB(Log_Buffer logB){
		LB = logB;
	}
	public static void init(Log_Buffer logB, PSQLutils psqluVarDB, PSQLutils psqluAnnotDB) {
		LB = logB;
		psqlVarDB = psqluVarDB;
		psqlAnnotDB = psqluAnnotDB;
		psqlar = new PsqlAnnotationRetrieve (LB, psqluAnnotDB);
		AnnotationDButils.init(LB, psqlAnnotDB);
		VariationDButils.init(LB, psqlVarDB);
		//setLibraryInformation();
	}

	/**
	 * Dumps the library information for all the cancer samples of protocol in the output file with the following format
	 * 
	 * lib_name:cancer:protocol:type:bam_file	matched_lib_name1:cancer:protocol:type:bam_file		matched_lib_name2:cancer:protocol:type:bam_file ...
	 * @param protocol
	 * @param output
	 */
	public static void dumpCancerLibraryInformatioInFile(String protocol, String output){
		
		FileOut out = new FileOut (LB, output, false);
		
		for (String lib:VariationDButils.getCancerLibrariesByProtocol(protocol)){
			LibraryInfo li = VariationDButils.getLibraryRecord(lib);
			Tuple <String, String> bm = AnnotationDButils.getBamFileLocation(lib);
			String bam = "-";
			if (bm != null){
				bam = bm.get_first();
			}
			out.write(li.getName() + ":" + li.getCancer() + ":" + li.getProtocol() + ":" + li.getSampleInfo() + ":" + bam);
			for (String mlib:VariationDButils.getMatchingLibraries(lib)){

				li = VariationDButils.getLibraryRecord(mlib);
				bm = AnnotationDButils.getBamFileLocation(mlib);
				bam = "-";
				if (bm != null){
					bam = bm.get_first();
				}
				out.write("\t" + li.getName() + ":" + li.getCancer() + ":" + li.getProtocol() + ":" + li.getSampleInfo() + ":" + bam);
			}
			out.writeln("");
		}
		
		out.close();
	}
	
	
	private static void setLibraryInformation(){
		
		libraryInformation= new HashMap <String, LibraryInfo> ();

		for (String l:VariationDButils.getLibraryList()){
			LibraryInfo libInfo = VariationDButils.getLibraryRecord(l);
			libraryInformation.put(l, libInfo);
		}

		tumorControlPairs = new HashMap <String, HashSet <String> > ();
		tumorTumorPairs = new HashMap <String, HashSet <String> > ();

		for (String lib:libraryInformation.keySet()){
			if (libraryInformation.get(lib).getCancer()){
				for (String mlib:VariationDButils.getMatchingLibraries(lib)){
					if (libraryInformation.containsKey(mlib)){
						if (libraryInformation.get(mlib).getCancer()){
							//it is a matched tumor sample
							if (!tumorTumorPairs.containsKey(lib)){
								tumorTumorPairs.put(lib, new HashSet <String> ());
							}
							tumorTumorPairs.get(lib).add(mlib);
						} else {
							//this is a matched control sample
							if (!tumorControlPairs.containsKey(lib)){
								tumorControlPairs.put(lib, new HashSet <String> ());
							}
							tumorControlPairs.get(lib).add(mlib);
						}
					}
				}
			}
		}
		
		bamFileLocation = new HashMap <String, Tuple <String, String>> ();		
		for (String lib:libraryInformation.keySet()){
			Tuple <String, String> bm = AnnotationDButils.getBamFileLocation(lib);
			if (bm != null){
				bamFileLocation.put(lib, bm);
			}
		}
		bamBrowsers = new HashMap <String, BAMBrowser> ();
		
	}

	public static boolean isInit(){
		return (psqlVarDB != null && psqlAnnotDB != null);
	}

	/**
	 * returns the variation annotation information for the input variation in the libName
	 * @param var
	 * @param libName
	 * @param matchedLibs
	 * @param libBamFile
	 * @param matchedBamFile
	 * @param useDatabase
	 * @param genomePath
	 * @param minBaseQuality
	 * @param minMappingQuality
	 * @return
	 */

	public static VariationInLibraryRecord getVariationInLibraryRecord(VariationRecord var, String libName, 
			ArrayList <String> matchedLibs, 
			String libBamFile, ArrayList <String> matchedBamFile, boolean useDatabase, String genomePath, int minBaseQuality, int minMappingQuality, String constantFile){

		// ESCA-JAVA0076:
		int alignmentWindow = 100;

		//LibraryInfo lr = VariationDButils.getLibraryRecord(libName);
		BAMBrowser tumorbw = BAMBrowser.getInstance(LB, libBamFile, libBamFile+BAMBrowser.INDEX_EXTENTION, genomePath, constantFile);
		if (tumorbw == null){
			if (libBamFile != null){
				LB.warning("bam file for " + libBamFile + " is NOT working");
			}
		}
		VariationAlignmentRecord tumorVArecord = null; 
		VariationObsRecord tumorVobs = null;

		ArrayList <ArrayList <String>> alignments = new ArrayList <ArrayList <String>> ();
		ArrayList <VariationObsRecord> controlVobs = new ArrayList <VariationObsRecord> ();
		ArrayList <String> curAlign = new ArrayList <String> ();

		if ( tumorbw != null){
			tumorVArecord = TumorControlAlignmentProcess.getAlignmentInfo (var, tumorbw, alignmentWindow, minBaseQuality, minMappingQuality);
			if (tumorVArecord != null){
				//LB.debug(tumorVArecord.toString());
				tumorVobs = new VariationObsRecord(tumorVArecord.getCoverage(), 
						tumorVArecord.getVariationObsCount(), 
						tumorVArecord.getGoodReads(), 
						tumorVArecord.getGoodVariationObsCount(), tumorVArecord.getReadsWithIndel(), 
						tumorVArecord.getObsMappingQuality(), 
						tumorVArecord.getObsBaseQuality());
				curAlign.add(libName + "\t" + tumorVArecord.toString());
				ArrayList <String> al = TumorControlAlignmentProcess.getAlignmentContents(tumorVArecord);
				if (al != null){
					curAlign.addAll(al);
				}
				alignments.add(curAlign);
			} 
			tumorbw.close();
		}

		ArrayList <VariationAlignmentRecord> controlVArecords = new ArrayList <VariationAlignmentRecord> (); 

		for (int i=0; i<matchedLibs.size(); i++){
			BAMBrowser controlbw= BAMBrowser.getInstance(LB, matchedBamFile.get(i), matchedBamFile.get(i)+BAMBrowser.INDEX_EXTENTION, genomePath, constantFile);
			VariationAlignmentRecord VArecord = null; 
			VariationObsRecord cVobs = null;
			if ( controlbw != null){
				VArecord = TumorControlAlignmentProcess.getAlignmentInfo (var, controlbw, alignmentWindow, minBaseQuality, minMappingQuality);
				if (VArecord != null){
					cVobs = new VariationObsRecord(VArecord.getCoverage(), 
							VArecord.getVariationObsCount(), 
							VArecord.getGoodReads(), 
							VArecord.getGoodVariationObsCount(), VArecord.getReadsWithIndel(), 
							VArecord.getObsMappingQuality(), 
							VArecord.getObsBaseQuality());

					controlbw.close();
					curAlign = new ArrayList <String> ();
					curAlign.add(matchedLibs.get(i) + "\t" + VArecord.toString());
					ArrayList <String> al = TumorControlAlignmentProcess.getAlignmentContents(VArecord);
					if (al != null){
						curAlign.addAll(al);
					}
				}
				alignments.add(curAlign);
			}
			controlVArecords.add(VArecord);
			controlVobs.add(cVobs);
		}

		// ESCA-JAVA0076:
		ArrayList <AnnotationSummary> externalAnnotations = null;
		VHDBAnnotationRecrod vhdbAR = null;

		ArrayList<String> mergedAlignments = mergeAlignments(alignments, 10);
		if (useDatabase){
			ArrayList <LibraryInfo> cancerLibsWithVariation = VariationDButils.getCancerLibraryRecordsWithSnp(var.getId());
			ArrayList <LibraryInfo> controlLibsWithVariation = VariationDButils.getControlLibraryRecordsWithSnp(var.getId());
			HashSet <String> vhdbAnnotations = VariationDButils.getAnnotationsInDB(var.getId());
			vhdbAR = new VHDBAnnotationRecrod(cancerLibsWithVariation, controlLibsWithVariation, vhdbAnnotations);
			externalAnnotations = psqlar.retrieveAnnotationsSummary(var.getChr(), 
				var.getStart(), var.getEnd(), 0);
		}
		
		VariationInLibraryRecord res = new VariationInLibraryRecord(var, libName, matchedLibs, 
				vhdbAR , externalAnnotations,  tumorVobs, controlVobs, mergedAlignments);	
		return res;
	}

	
	/**
	 * returns the variation annotation information for the input variation in the libInfo without accessing the database.
	 * @param var
	 * @param libName
	 * @param libInfoFile
	 * @param genomePath
	 * @param minBaseQuality
	 * @param minMappingQuality
	 * @return
	 */

	public static VariationInLibraryRecord getVariationInLibraryRecordNoDatabaseAccess(VariationRecord var, String libName, String libInfoFile, 
			String genomePath, int minBaseQuality, int minMappingQuality, String constantFile){

		String libInfo = getLibraryInfoFromFile(libName, libInfoFile);
		//System.out.println("lib:"+libName + " info:" + libInfo + " file:" + libInfoFile);
		//LB.die();
		if (libInfo  == null || libInfo .length() == 0){
			//no information for library in file.
			LB.warning("no information found for " + libName + " in " + libInfoFile);
			return null;
		}

 
		// ESCA-JAVA0076:
		

		/**
		 * format:
		 * lib_name:cacner:protocol:type:bam_file	matched_libs:cancer:protocol:type:bam_file ...
		 */
		final int BAM_INDEX = 4;
		
		String [] libraryRecords = libInfo.split("\t");
		String [] targetLibInfo = libraryRecords[0].split(":");
		
		String targetBamFile = null;
		if (!targetLibInfo[BAM_INDEX].equals("-") && !targetLibInfo[BAM_INDEX].toUpperCase().equals("NA")){
			targetBamFile  = targetLibInfo[BAM_INDEX];
		}
		
		ArrayList <String> matchedLibNames = new ArrayList <String> ();
		ArrayList <String> matchedBamFiles = new ArrayList <String> ();
		for (int i=1; i<libraryRecords.length; i++){
			String [] matchedLibInfo = libraryRecords[i].split(":");
			matchedLibNames.add(libraryRecords[i]);
			if (!matchedLibInfo[BAM_INDEX].equals("-") && !matchedLibInfo[BAM_INDEX].toUpperCase().equals("NA")){
				matchedBamFiles.add(matchedLibInfo[BAM_INDEX]);
			} else {
				matchedBamFiles.add(null);
			}
		}
		
		return getVariationInLibraryRecord(var, libName, matchedLibNames,	targetBamFile, matchedBamFiles, false, 
				genomePath, minBaseQuality, minMappingQuality, constantFile);
	}


	/**
	 * returns the variation annotation information for the input variation in the libName.
	 * The AnnotatedVariation record contains the VHDB annotation information so no need to recompute it.
	 * @param var
	 * @param libName
	 * @param matchedLibs
	 * @param libBamFile
	 * @param matchedBamFile
	 * @param genomePath
	 * @param minBaseQuality
	 * @param minMappingQuality
	 * @return
	 */
	public static VariationInLibraryRecord getVariationInLibraryRecord(AnnotatedVariation var, String libName, 
			ArrayList <String> matchedLibs, 
			String libBamFile, ArrayList <String> matchedBamFile, String genomePath, int minBaseQuality, int minMappingQuality, String constantFile){

		// ESCA-JAVA0076:
		int alignmentWindow = 100;


		BAMBrowser tumorbw = BAMBrowser.getInstance(LB, libBamFile, libBamFile+BAMBrowser.INDEX_EXTENTION, genomePath, constantFile);
		VariationAlignmentRecord tumorVArecord = null; 
		VariationObsRecord tumorVobs = null;

		ArrayList <ArrayList <String>> alignments = new ArrayList <ArrayList <String>> ();
		ArrayList <VariationObsRecord> controlVobs = new ArrayList <VariationObsRecord> ();
		ArrayList <String> curAlign = new ArrayList <String> ();

		String cancerLibs = "";
		for (LibraryInfo r:var.getVHDB_annotationRecord().getCancerLibs()){
			if (cancerLibs.length() == 0){
				cancerLibs = r.getName();
			} else {
				cancerLibs += "," + r.getName();
			}
		}
		VariationRecord vr = new VariationRecord (var.getType(), var.getChr(), var.getId(), var.getStart(), 
				var.getEnd(), var.getObs(), var.getRef(), cancerLibs, var.getSynTage(), 
									var.getVHDB_annotationRecord().getCancerLibs().size(), 
									var.getVHDB_annotationRecord().getControlLibs().size(), null);
		if ( tumorbw != null){
			
			tumorVArecord = TumorControlAlignmentProcess.getAlignmentInfo (vr, tumorbw, alignmentWindow, minBaseQuality, minMappingQuality);
			if (tumorVArecord != null){
				tumorVobs = new VariationObsRecord(tumorVArecord.getCoverage(), 
						tumorVArecord.getVariationObsCount(), 
						tumorVArecord.getGoodReads(), 
						tumorVArecord.getGoodVariationObsCount(), tumorVArecord.getReadsWithIndel(),
						tumorVArecord.getObsMappingQuality(), 
						tumorVArecord.getObsBaseQuality());
				curAlign.add(libName + "\t" + tumorVArecord.toString());
				ArrayList <String> al = TumorControlAlignmentProcess.getAlignmentContents(tumorVArecord);
				if (al != null){
					curAlign.addAll(al);
				}
				alignments.add(curAlign);

			}

			tumorbw.close();
		}


		ArrayList <VariationAlignmentRecord> controlVArecords = new ArrayList <VariationAlignmentRecord> (); 

		for (int i=0; i<matchedLibs.size(); i++){
			BAMBrowser controlbw= BAMBrowser.getInstance(LB, matchedBamFile.get(i), matchedBamFile.get(i)+BAMBrowser.INDEX_EXTENTION, genomePath, constantFile);
			VariationAlignmentRecord VArecord = null; 
			VariationObsRecord cVobs = null;
			if ( controlbw != null){
				VArecord = TumorControlAlignmentProcess.getAlignmentInfo (vr, controlbw, alignmentWindow, minBaseQuality, minMappingQuality);
				if (VArecord != null){
					cVobs = new VariationObsRecord(VArecord.getCoverage(), 
							VArecord.getVariationObsCount(), 
							VArecord.getGoodReads(), 
							VArecord.getGoodVariationObsCount(), VArecord.getReadsWithIndel(), 
							VArecord.getObsMappingQuality(), 
							VArecord.getObsBaseQuality());

					controlbw.close();
					curAlign = new ArrayList <String> ();
					curAlign.add(matchedLibs.get(i)+ "\t" + VArecord.toString());
					ArrayList <String> al = TumorControlAlignmentProcess.getAlignmentContents(VArecord);
					if (al != null){
						curAlign.addAll(al);
					}
				}
				alignments.add(curAlign);
			}
			controlVArecords.add(VArecord);
			controlVobs.add(cVobs);
		}

		// ESCA-JAVA0076:
		ArrayList<String> mergedAlignments = mergeAlignments(alignments, 10);
		ArrayList <AnnotationSummary> externalAnnotations = psqlar.retrieveAnnotationsSummary(var.getChr(), 
				var.getStart(), var.getEnd(), 0);
		VariationInLibraryRecord res = new VariationInLibraryRecord(vr, libName, matchedLibs, 
				var.getVHDB_annotationRecord(), externalAnnotations,  tumorVobs, controlVobs, mergedAlignments);	
		return res;
	}

	/**
	 * returns the variation annotation information for the input variation in the libName.
	 * The AnnotatedVariation record contains the VHDB annotation information so no need to recompute it.
	 * @param var
	 * @param libName
	 * @param genomePath
	 * @param minBaseQuality
	 * @param minMappingQuality
	 * @return
	 */
	public static VariationInLibraryRecord getVariationInLibraryRecord(AnnotatedVariation var, String libName, 
			String genomePath, int minBaseQuality, int minMappingQuality, String constantFile){


		ArrayList <String> matchedLibs = new ArrayList <String> ();
		
		Tuple <String, String> t = AnnotationDButils.getBamFileLocation(libName);
		String libBamFile = null;
		if (t != null){
			libBamFile = t.get_first();
		}
		
		ArrayList <String> matchedBamFile = new ArrayList <String> ();
		for (String mlib:VariationDButils.getMatchingLibraries(libName)){
			t = AnnotationDButils.getBamFileLocation(mlib);
			if (t != null){
				matchedBamFile.add(t.get_first());
			} else {
				matchedBamFile.add(null);
			}
			matchedLibs.add(VariationDButils.getLibraryRecord(mlib).toString());
		}
		return getVariationInLibraryRecord(var, VariationDButils.getLibraryRecord(libName).toString(), 
				matchedLibs, libBamFile, matchedBamFile, genomePath, minBaseQuality, minMappingQuality, constantFile);
	}

	/**
	 * Returns the variation annotation information for the input variation in the libName.
	 * 
	 * @param var
	 * @param libName
	 * @param genomePath
	 * @param minBaseQuality
	 * @param minMappingQuality
	 * @return
	 */
	public static VariationInLibraryRecord getVariationInLibraryRecord(VariationRecord var, String libName, 
			String genomePath, int minBaseQuality, int minMappingQuality, String constantFile){


		ArrayList <String> matchedLibs = new ArrayList <String> ();
		Tuple <String, String> t = AnnotationDButils.getBamFileLocation(libName);
		//LB.debug("getting bam file for " + libName);
		String libBamFile = null;
		if (t != null){
			libBamFile = t.get_first();
		} else {
			LB.warning("no bam file was found for library " + libName);
		}
		//LB.debug("bam file for " + libName + "\t" +  libBamFile);
		ArrayList <String> matchedBamFile = new ArrayList <String> ();
		for (String mlib:VariationDButils.getMatchingLibraries(libName)){
			matchedLibs.add(VariationDButils.getLibraryRecord(mlib).toString());
			t = AnnotationDButils.getBamFileLocation(mlib);
			if (t != null){
				matchedBamFile.add(t.get_first());
			} else {
				LB.warning("no bam file was found for matched library " + libName);
				matchedBamFile.add(null);
			}
		}
		
		return getVariationInLibraryRecord(var, VariationDButils.getLibraryRecord(libName).toString(), 
				matchedLibs, libBamFile, matchedBamFile, true, genomePath, minBaseQuality, minMappingQuality, constantFile);
	}

	
	/**
	 * returns the library information for 
	 * @param libInfoFile
	 * @param libName
	 * @return
	 */
	private static String getLibraryInfoFromFile(String libName, String libInfoFile) {
		/**
		 * format:
		 * lib_name:cacner:protocol:type:bam_file	matched_libs:cancer:protocol:type:bam_file ...
		 */
		FileIn in = new FileIn (LB, libInfoFile, "", false);
		String libInfo = null;
		String [] line = null;
		
		while ((line = in.get_next())!=null){
			if (line[0].startsWith(libName + ":")){
				libInfo = line[0];
				break;
			}
		}
		in.close();
		return libInfo;
	}

	/**
	 * returns the merged alignment contents for a set of libraries at one variation location. 
	 * The input is a collection of alignments along with the Variation information. 
	 * The libraries are all from the same source (eg. they are matched cancer/control pair) therefore must be written side by side.
	 * @param libAlignments
	 * @param interAlignSpace
	 * @return
	 */
	private static ArrayList <String> mergeAlignments(ArrayList<ArrayList<String>> libAlignments, int interAlignSpace) {
		ArrayList<String> alignments = null;
		for (ArrayList<String>t: libAlignments){
			if (alignments == null){
				alignments = new ArrayList<String> (t);
			} else {
				alignments = mergeTwoAlignments(alignments, t, interAlignSpace);
			}
		}
		return alignments;
	}

	/**
	 * merging two set of mapped alignment to stand side by side.
	 * @param align1
	 * @param align2
	 * @param interAlignSpace
	 * @return
	 */
	private static ArrayList<String> mergeTwoAlignments(
			ArrayList<String> align1, ArrayList<String> align2, int interAlignSpace) {

		ArrayList <String> res = new ArrayList <String> ();

		int maxAlignLen1 = 0;
		int align1Size = 0;
		if (align1 != null){
			for (String s:align1){
				maxAlignLen1 = Utils.max2(s.length(), maxAlignLen1);
			}
			align1Size = align1.size();
		}

		int maxAlignLen2 = 0;
		int align2Size = 0;
		if (align2 != null){
			for (String s:align2){
				maxAlignLen2 = Utils.max2(s.length(), maxAlignLen2);
			}
			align2Size = align2.size();
		}


		int i = 0;

		for (; i < Utils.min2(align1Size, align2Size); i++){
			// ESCA-JAVA0285:
			res.add(align1.get(i) + 
					Utils.repeatString(" ", maxAlignLen1 - align1.get(i).length()) + 
					Utils.repeatString(" ", interAlignSpace) + 
					align2.get(i) + 
					Utils.repeatString(" ", maxAlignLen2 - align2.get(i).length()) );
			//String s = align1.get(i) + 	Utils.repeatString(" ", maxAlignLen1 - align1.get(i).length());
			//LB.debug(s + "len:"+s.length());
		}

		for (int j = i; j < align1Size; j++){
			// ESCA-JAVA0285:
			res.add(align1.get(j) +
					Utils.repeatString(" ", maxAlignLen1 - align1.get(j).length()) + 
					Utils.repeatString(" ", interAlignSpace) +
					Utils.repeatString(" ", maxAlignLen2));

		}

		for (int j = i; j < align2Size; j++){
			// ESCA-JAVA0285:
			res.add(Utils.repeatString(" ", maxAlignLen1) + 
					Utils.repeatString(" ", interAlignSpace) + 
					align2.get(j) + 
					Utils.repeatString(" ", maxAlignLen2 - align2.get(j).length()));
		}


		return res;
	}

	public static Integer getVariationInLibScore(VariationInLibraryRecord vilr) {
		int score = 0;
		int i=0;
		boolean varObsInControl = false;
		for (VariationObsRecord obs:vilr.getObsInMatchedLibs()){
			try {

				if (obs.getGoodVarObsCount() != 0 && 
						!VariationDButils.isCancerLibrary(vilr.getMatchedLibs().get(i))){
					varObsInControl = true;
				}
			} catch (Exception e) {
				continue;
			}
			i++;
		}
		if (!varObsInControl){
			score = 1000;
		}

		score -= vilr.getVHDB_annotation().getControlLibs().size(); //number of normal libraries that contain the variation
		return score;
	}


	public static VERIFICATION_TYPE verifyVariation(VariationRecord variation, String genomePath, int minBaseQuality, int minMappingQuality, String constantFile){
		if (libraryInformation == null){
			setLibraryInformation();
		}
		
		HashSet <String> cancerLibs = new HashSet <String> (); //cancer libraries that the variation occurs in
		int genomeCancerLibs = 0;
		int transcriptomeCancerLibs = 0;
		
		if (variation.getLibraryIds() != null && variation.getLibraryIds().length() != 0){
			for (String l:variation.getLibraryIds().split(",")){ 
				cancerLibs.add(l);
			}
		} else {
			for (String l:VariationDButils.getLibrariesWithVariation(variation)){
				if (libraryInformation.containsKey(l) && libraryInformation.get(l).getCancer()){
					cancerLibs.add(l);
				}
			}
		}
		
		for (String l:cancerLibs){
			if (libraryInformation.containsKey(l) ){
				if(libraryInformation.get(l).getProtocol().toLowerCase().contains("transcript")){
					transcriptomeCancerLibs++;
				} else {
					genomeCancerLibs ++;
				}
			}
		}
		
		//First checking for RNA_EDITS
		if (genomeCancerLibs == 0 && variation.getType() == VariationRecord.SNP_CLASS){
			boolean isSeenInGenomic = false;
			boolean theresCoverage = false;
			for (String lib:cancerLibs){
				if (tumorTumorPairs.containsKey(lib)){
					for (String mlib:tumorTumorPairs.get(lib)){
						if (!libraryInformation.containsKey(mlib) || 
								libraryInformation.get(mlib).getProtocol().toLowerCase().contains("trans") ){
							//if this is also a transcriptome then skip
							continue;
						}
						if (bamFileLocation.containsKey(mlib)){
							if (!bamBrowsers.containsKey(mlib)){
								bamBrowsers.put(mlib, BAMBrowser.getInstance(LB, 
										bamFileLocation.get(mlib).get_first(), 
										bamFileLocation.get(mlib).get_second(), genomePath, constantFile));
							}
							if (bamBrowsers.get(mlib) == null){
								continue;
							}
							VariationObservationRecord vobs = bamBrowsers.get(mlib).getObservationRecord(variation, minBaseQuality, minMappingQuality);
							if (vobs == null){
								continue;
							}
							if(vobs.getVariationObsCount() > 0){
								//seen in a genomic tumor therefore cannot be RNA_EDIT
								isSeenInGenomic = true;
								break;
							}
							if (vobs.getCoverage() > MIN_COVERAGE){
								theresCoverage = true;
								break;
							}
						}
					}					
				}
				if (isSeenInGenomic || theresCoverage){
					break;
				}
			}
			
			if (!isSeenInGenomic && theresCoverage){
				/*
				 * it is most like an RNA_EDIT, since the mutation exists in 
				 * a transcriptome cancer but does not exists in its matching normal
				 */
				return VERIFICATION_TYPE.RNA_EDIT;
			}
				
			if (!isSeenInGenomic){
				//there's no genomic information with coverage at snp to verify the RNA_EDIT
				if (transcriptomeCancerLibs > MAX_TRANSCRIPT_LIBRARIES){
					//the fact that it occurs in many transcriptomes and not in any normal raises the suspicious that it's RNA_EDIT
					return VERIFICATION_TYPE.RNA_EDIT_PUTATIVE;
				}
			}
		}
		
		//check for somaticity, if you are here, it's most likely not RNA_EDIT
		int seenInControl = 0;
		int notSeenInControl = 0;
		for (String lib:cancerLibs){
			boolean isSeenInControl = false;
			boolean theresCoverage = false;
			VariationObservationRecord tumorVobs = new VariationObservationRecord(null, 0, 0, 0, 0, 0, 0);
			double tumorVarObsRatio = 0; 
			if (bamFileLocation.containsKey(lib)){
				if (!bamBrowsers.containsKey(lib)){
					bamBrowsers.put(lib, BAMBrowser.getInstance(LB, 
							bamFileLocation.get(lib).get_first(), 
							bamFileLocation.get(lib).get_second(), genomePath, constantFile));
				}
				if (bamBrowsers.get(lib) == null){
					continue;
				}
				tumorVobs = bamBrowsers.get(lib).getObservationRecord(variation, minBaseQuality, minMappingQuality);
				if(tumorVobs == null){
					continue;
				}
				if (tumorVobs.getCoverage() != 0){
					tumorVarObsRatio = ((double) tumorVobs.getVariationObsCount()) / tumorVobs.getCoverage() ;
				}
			}
			
			if (tumorControlPairs.containsKey(lib)){
				for (String mlib:tumorControlPairs.get(lib)){
					if (bamFileLocation.containsKey(mlib)){
						if (!bamBrowsers.containsKey(mlib)){
							bamBrowsers.put(mlib, BAMBrowser.getInstance(LB, 
									bamFileLocation.get(mlib).get_first(), 
									bamFileLocation.get(mlib).get_second(), genomePath, constantFile));
						}
						if (bamBrowsers.get(mlib) == null){
							continue;
						}
						VariationObservationRecord controlVobs = bamBrowsers.get(mlib).getObservationRecord(variation, minBaseQuality, minMappingQuality);
						if(controlVobs == null){
							continue;
						}

						double controlVarObsRatio = 0; 
						if (controlVobs.getCoverage()!=0){ 
							controlVarObsRatio = ((double) controlVobs.getVariationObsCount()) / controlVobs.getCoverage() ;
						}

						if(controlVarObsRatio > tumorVarObsRatio * TUMOR_COUNTROL_VAROBS_RATIO){
							//seen in a genomic tumor therefore cannot be RNA_EDIT
							isSeenInControl= true;
							break;
						}
						if (controlVobs.getCoverage() > MIN_COVERAGE){
							theresCoverage = true;
						}
					}
				}					
			}
			if (isSeenInControl){
				seenInControl++;
			} else if(theresCoverage){
				notSeenInControl ++;
				//not seen in control
			}
		}
		
		if (notSeenInControl != 0 && seenInControl == 0){
			return VERIFICATION_TYPE.SOMATIC;
		}
		if (notSeenInControl >= seenInControl){
			//there's more evidence that this is somatic
			return VERIFICATION_TYPE.SOMATIC_PUTATIVE;
		}
		return VERIFICATION_TYPE.GERMLINE;
	}


	/**
	 * Produces an alignment report in the html format for a group of variations.
	 * @param output
	 * @param clusterName
	 * @param variations
	 * @param genomePath
	 * @param minBaseQuality
	 * @param minMappingQuality
	 * @param constantFile
	 * @return
	 */
	public static AlignClusterRecord reportAlignments(String output, String clusterName, ArrayList<VariationRecord> variations, 
			String genomePath, int minBaseQuality, int minMappingQuality, String constantFile){

		int somatic = 0;
		int somaticPutative = 0;
		int rnaEdit = 0;
		int germline = 0;
		int strong = 0;
		int weak = 0;
		int notseen = 0;
		int nodata = 0;
		
		int somaticObs = 0;
		int somaticPutativeObs = 0;
		int rnaEditObs = 0;
		int germlineObs = 0;
		int strongObs = 0;
		int weakObs = 0;
		int notseenObs = 0;
		int nodataObs = 0;

		StringBuffer sb = new StringBuffer ();

		for (VariationRecord var:variations){
			LB.debug("\twriting alignment for " + var.getChr() + "\t" + var.getStart());		
			int curSomatic = 0;
			int curSomaticPutative = 0;
			int curGermline = 0;
			int curRnaEdit = 0;
			int curStrong = 0;
			int curWeak = 0;
			int curNotseen = 0;
			int curNodata = 0;

			for (String lib:var.getLibraryIds().split(",")){
				LB.debug("processing " + var.toString() + " in lib " + lib);
				VariationInLibraryRecord vilr = AlignmentUtils.getVariationInLibraryRecord(var, lib, genomePath, minBaseQuality, minMappingQuality, constantFile);
				VERIFICATION_TYPE vt = vilr.getVariationType();

				if (vt == VERIFICATION_TYPE.SOMATIC){
					curSomatic ++;
				} else if (vt == VERIFICATION_TYPE.SOMATIC_PUTATIVE){
					curSomaticPutative++;
				} else if (vt == VERIFICATION_TYPE.GERMLINE){
					curGermline ++;
				} else if (vt == VERIFICATION_TYPE.RNA_EDIT){
					curRnaEdit ++;
				} else if (vt == VERIFICATION_TYPE.SEEN_STRONG){
					curStrong ++;
				} else if (vt == VERIFICATION_TYPE.SEEN_WEAK){
					curWeak ++;
				} else if (vt == VERIFICATION_TYPE.NOT_SEEN){
					curNotseen ++;
				} else if (vt == VERIFICATION_TYPE.NO_DATA){
					curNodata ++;
				}

				sb.append(vt.toString() + "\n" + vilr.toString());
			}
			
			somaticObs += curSomatic;
			somaticPutativeObs += curSomaticPutative;
			germlineObs += curGermline;
			rnaEditObs += curRnaEdit;
			strongObs += curStrong;
			weakObs += curWeak;
			notseenObs += curNotseen;
			nodataObs += curNodata;
			
			
			if (curRnaEdit > 0) {
				rnaEdit ++;
			} else if (curSomatic > curGermline){
				somatic ++;
			} else if (curSomaticPutative > curGermline){
				somaticPutative ++;
			}else if (curGermline > 0){
				germline ++;
			} else if (curStrong > 0){
				strong ++;
			} else if (curWeak> 0){
				weak ++;
			} else if (curNotseen > 0){
				notseen ++;
			} else {
				nodata ++;
			}

			sb.append("-----------------------------------------\n");
		}
		
		AlignClusterRecord ar = new AlignClusterRecord(somatic, somaticPutative, germline, rnaEdit, strong, weak, notseen, nodata, somaticObs, somaticPutativeObs, germlineObs, rnaEditObs, strongObs, weakObs, notseenObs, nodataObs);		
		
		HTMLOut html = new HTMLOut(LB, output + "/" + clusterName + ".html");
		html.head_no_wrap();
		
 
		StringBuffer sbs = new StringBuffer ();
		sbs.append("<PRE>");
		sbs.append(ar.toString() + "<br>");
		String ss = sb.toString().replace("\n", "<br>");
		sbs.append(ss.replace("\t", TAB_STRING));
		sbs.append("</PRE>");
		html.p(sbs.toString());
		html.close();


		
		return ar;
	}

	public static boolean testBamFile(String lib, String genomePath, String constantFile){
		Tuple<String, String> bamFile = AnnotationDButils.getBamFileLocation(lib);
		if (bamFile == null){
			LB.notice("no record in bam file location database for " + lib);
			return false;
		}
		boolean b = BAMBrowser.testBamFile(LB, bamFile.get_first(), bamFile.get_second(), genomePath, constantFile);
		if (!b){
			LB.notice("error in bam  " + bamFile.get_first() +"\t"+bamFile.get_second());
		}
		return b;
	}
	
	/**
	 * Writes the alignment reports at each variation location in each library (writing the alignment for each variation first)
	 * 
	 * 			v1
	 *    l1
	 *    l2
	 *    l3
	 *   ----
	 *   		v2
	 *    l1
	 *    l2
	 *    l3 
	 *   
	 *   ----
	 * 
	 * @param html
	 * @param summary
	 * @param variations
	 * @param libs
	 * @param libraryInfoFile
	 * @param genomePath
	 * @param minBaseQuality
	 * @param minMappingQuality
	 * @param constantFile
	 */
	public static void variationsAlignmentsInLibraries(HTMLOut html, FileOut summary, ArrayList <VariationRecord> variations, HashSet <String> libs, String libraryInfoFile, 
			String genomePath, int minBaseQuality, int minMappingQuality, String constantFile){
		
		StringBuffer sb = new StringBuffer ();
		StringBuffer summaryBuffer = new StringBuffer ();
		int somatic = 0;
		int somaticPutative = 0;
		int rnaEdit = 0;
		int germline = 0;
		int strong = 0;
		int weak = 0;
		int notseen = 0;
		int nodata = 0;
		
		int somaticObs = 0;
		int somaticPutativeObs = 0;
		int rnaEditObs = 0;
		int germlineObs = 0;
		int strongObs = 0;
		int weakObs = 0;
		int notseenObs = 0;
		int nodataObs = 0;
		int verified = 0;
		HashSet <String> libsWithVariation = new HashSet<String> ();
		for (VariationRecord var:variations){
			LB.debug("processing " + var.toString());
			int curSomatic = 0;
			int curSomaticPutative = 0;
			int curGermline = 0;
			int curRnaEdit = 0;
			int curStrong= 0;
			int curWeak = 0;
			int curNotseen = 0;
			int curNodata = 0;
			StringBuffer summaryb = new StringBuffer ();
			summaryb.append(var.toString() + "\t");
			StringBuffer cursb = new StringBuffer ();
			boolean first = true;
			boolean variationVerified = false;
			for (String lib:libs){
				VariationInLibraryRecord vilr = null;
				if (Utils.fileExists(libraryInfoFile)){
					vilr = AlignmentUtils.getVariationInLibraryRecordNoDatabaseAccess(var, lib, libraryInfoFile, genomePath, minBaseQuality, minMappingQuality, constantFile);
				} else {
					vilr = AlignmentUtils.getVariationInLibraryRecord(var, lib, genomePath, minBaseQuality, minMappingQuality, constantFile);
				}
				if (vilr == null){
					cursb.append("NO DATA FOR " + lib + "\n");
					//summaryb.append("NULL");
					continue;
				}
				VERIFICATION_TYPE vt = vilr.getVariationType();
				boolean add = false;
				if (vt == VERIFICATION_TYPE.SOMATIC){
					add = true;
					curSomatic ++;
				} else if (vt == VERIFICATION_TYPE.SOMATIC_PUTATIVE){
					curSomaticPutative++;
				} else if (vt == VERIFICATION_TYPE.GERMLINE){
					add = true;
					curGermline ++;
				} else if (vt == VERIFICATION_TYPE.RNA_EDIT){
					curRnaEdit ++;
				} else if (vt == VERIFICATION_TYPE.SEEN_STRONG){
					add = true;
					curStrong ++;
				} else if (vt == VERIFICATION_TYPE.SEEN_WEAK || vt == VERIFICATION_TYPE.GERMLINE_PUTATIVE){
					curWeak ++;
				} else if (vt == VERIFICATION_TYPE.NOT_SEEN){
					curNotseen ++;
				} else if (vt == VERIFICATION_TYPE.NO_DATA){
					curNodata ++;
				}
				
				if (add){
					if (first){
						summaryb.append(lib + ":");
						first = false;
					} else {
						summaryb.append("," + lib + ":");
					}
					summaryb.append(vt.toString());
					variationVerified = true;
					libsWithVariation.add(lib);
				}
				cursb.append(vt.toString() + "\n" + vilr.toString());
			}
			if (variationVerified){
				summaryBuffer.append(summaryb.toString() + "\n");
				verified ++;
			}
			if (curRnaEdit > 0) {
				rnaEdit ++;
			} else if (curSomatic > curGermline){
				somatic ++;
			} else if (curSomaticPutative > curGermline){
				somaticPutative ++;
			}else if (curGermline > 0){
				germline ++;
			} else if (curStrong> 0){
				strong ++;
			} else if (curWeak> 0){
				weak ++;
			} else if (curNotseen > 0){
				notseen ++;
			} else {
				nodata ++;
			}

			somaticObs += curSomatic;
			somaticPutativeObs += curSomaticPutative;
			germlineObs += curGermline;
			rnaEditObs += curRnaEdit;
			strongObs += curStrong;
			weakObs += curWeak;
			notseenObs += curNotseen;
			nodataObs += curNodata;
			sb.append(var.toString() + "\n");
			sb.append("Somatics:"+curSomatic + "\tNormals:" + curGermline + "\tRNA_edits:" + 
					curRnaEdit + "\tSeen_strong:" + curStrong+ "\tSeen_weak:" + curWeak+ "\tNot_variation_seen:" + curNotseen + "\tNo_data:" + curNodata + "\n");
			sb.append(cursb);
			sb.append("------------------------------------------\n");
		}
		AlignClusterRecord ar = new AlignClusterRecord(somatic, somaticPutative, germline, 
				rnaEdit, strong, weak, notseen, nodata, somaticObs, somaticPutativeObs, germlineObs, rnaEditObs, strongObs, weakObs, notseenObs, nodataObs);
		summary.writeln("number_of_variations_in_VHDB:" + variations.size() + "\tverified_variations:" + verified + "\tsamples_with_variations:"+ libsWithVariation.size() + "\t" + ar.toString());
		summary.writeln(summaryBuffer.toString());
		StringBuffer sbs = new StringBuffer ();
		sbs.append("<PRE>");
		sbs.append(ar.toString() + "<br><br>");
		String ss = sb.toString().replace("\n", "<br>");
		sbs.append(ss.replace("\t", TAB_STRING));
		sbs.append("</PRE>");
		html.p(sbs.toString());
	}
	
	
	/**
	 * Writes the alignment reports at each variation location in each library (writing the alignment for each variation first)
	 * 
	 * 			v1
	 *    l1
	 *    l2
	 *    l3
	 *   ----
	 *   		v2
	 *    l1
	 *    l2
	 *    l3 
	 *   
	 *   ----
	 * 
	 * @param html
	 * @param summary
	 * @param variations
	 * @param libs
	 * @param libraryInfoFile
	 * @param genomePath
	 * @param minBaseQuality
	 * @param minMappingQuality
	 * @param constantFile
	 */
	public static void variationsAlignmentsInMutatedLibraries(HTMLOut html, FileOut summary, ArrayList <VariationRecord> variations, String libraryInfoFile, 
			String genomePath, int minBaseQuality, int minMappingQuality, String constantFile){
		
		StringBuffer sb = new StringBuffer ();
		StringBuffer summaryBuffer = new StringBuffer ();
		int somatic = 0;
		int somaticPutative = 0;
		int rnaEdit = 0;
		int germline = 0;
		int strong = 0;
		int weak = 0;
		int notseen = 0;
		int nodata = 0;
		
		int somaticObs = 0;
		int somaticPutativeObs = 0;
		int rnaEditObs = 0;
		int germlineObs = 0;
		int strongObs = 0;
		int weakObs = 0;
		int notseenObs = 0;
		int nodataObs = 0;
		int verified = 0;
		HashSet <String> libsWithVariation = new HashSet<String> ();
		HashSet <String> libsWithSomaticVariation = new HashSet<String> ();
		for (VariationRecord var:variations){
			LB.debug("processing " + var.toString());
			int curSomatic = 0;
			int curSomaticPutative = 0;
			int curGermline = 0;
			int curRnaEdit = 0;
			int curStrong= 0;
			int curWeak = 0;
			int curNotseen = 0;
			int curNodata = 0;
			StringBuffer summaryb = new StringBuffer ();
			summaryb.append(var.toString() + "\t");
			StringBuffer cursb = new StringBuffer ();
			boolean first = true;
			boolean variationVerified = false;
			boolean somaticVerified = false;
			for (String lib:var.getLibraryIds().split(",")){
				VariationInLibraryRecord vilr = null;
				if (libraryInfoFile != null){
					vilr = AlignmentUtils.getVariationInLibraryRecordNoDatabaseAccess(var, lib, libraryInfoFile, genomePath, minBaseQuality, minMappingQuality, constantFile);
				} else {
					vilr = AlignmentUtils.getVariationInLibraryRecord(var, lib, genomePath, minBaseQuality, minMappingQuality, constantFile);
				}
				VERIFICATION_TYPE vt =  VERIFICATION_TYPE.NO_DATA;
				if (vilr != null){
					vt = vilr.getVariationType();					
				}
				if (vt == VERIFICATION_TYPE.SOMATIC){
					curSomatic ++;
					variationVerified = true;
					somaticVerified = true;
				} else if (vt == VERIFICATION_TYPE.SOMATIC_PUTATIVE){
					curSomaticPutative++;
				} else if (vt == VERIFICATION_TYPE.GERMLINE){
					variationVerified = true;
					curGermline ++;
				} else if (vt == VERIFICATION_TYPE.RNA_EDIT){
					curRnaEdit ++;
				} else if (vt == VERIFICATION_TYPE.SEEN_STRONG){
					variationVerified = true;
					curStrong ++;
				} else if (vt == VERIFICATION_TYPE.SEEN_WEAK || vt == VERIFICATION_TYPE.GERMLINE_PUTATIVE){
					curWeak ++;
				} else if (vt == VERIFICATION_TYPE.NOT_SEEN){
					curNotseen ++;
				} else if (vt == VERIFICATION_TYPE.NO_DATA){
					curNodata ++;
				}
				if (first){
					summaryb.append(lib + ":");
					first = false;
				} else {
					summaryb.append("," + lib + ":");
				}
				if (vilr != null){
					summaryb.append(vt.toString());
				} else {
					summaryb.append("NO_BAM_FILE");
				}
				if (variationVerified){
					libsWithVariation.add(lib);
				}
				if (somaticVerified){
					libsWithSomaticVariation.add(lib);
				}
				if (vilr != null){
					cursb.append(vt.toString() + "\n" + vilr.toString());
				} else {
					cursb.append(vt.toString() + "\nNO BAM FILE\n");
				}
			}

			summaryBuffer.append(summaryb.toString() + "\n");
			if (variationVerified){
				verified ++;
			}
			if (curRnaEdit > 0) {
				rnaEdit ++;
			} else if (somaticVerified){
				somatic ++;
			} else if (curSomaticPutative > curGermline){
				somaticPutative ++;
			}else if (curGermline > 0){
				germline ++;
			} else if (curStrong> 0){
				strong ++;
			} else if (curWeak> 0){
				weak ++;
			} else if (curNotseen > 0){
				notseen ++;
			} else {
				nodata ++;
			}

			somaticObs += curSomatic;
			somaticPutativeObs += curSomaticPutative;
			germlineObs += curGermline;
			rnaEditObs += curRnaEdit;
			strongObs += curStrong;
			weakObs += curWeak;
			notseenObs += curNotseen;
			nodataObs += curNodata;
			sb.append(var.toString() + "\n");
			sb.append("Somatics:"+curSomatic + "\tGermline:" + curGermline + "\tRNA_edits:" + 
					curRnaEdit + "\tSeen_strong:" + curStrong+ "\tSeen_weak:" + curWeak+ "\tNot_seen:" + curNotseen + "\tNo_coverage:" + curNodata + "\n");
			sb.append(cursb);
			sb.append("------------------------------------------\n");
		}
		AlignClusterRecord ar = new AlignClusterRecord(somatic, somaticPutative, germline, 
				rnaEdit, strong, weak, notseen, nodata, somaticObs, somaticPutativeObs, germlineObs, rnaEditObs, strongObs, weakObs, notseenObs, nodataObs);
		summary.writeln(VariationRecord.header() + "\tvalidation_results");
		summary.writeln("Total variations:" + variations.size() + "\tVerified variations:" + verified + "\tVerified somatic variations:" + somatic + "\tSamples with verified variations:"+ libsWithVariation.size() + "\tSamples with verified somatic variations:"+ libsWithSomaticVariation.size() /*+ "\t" + ar.toString()*/);
		summary.writeln(summaryBuffer.toString());
		StringBuffer sbs = new StringBuffer ();
		sbs.append("<PRE>");
		sbs.append(ar.toString() + "<br><br>");
		String ss = sb.toString().replace("\n", "<br>");
		sbs.append(ss.replace("\t", TAB_STRING));
		sbs.append("</PRE>");
		html.p(sbs.toString());
	}

	/**
	 * setting the BAMBrowsers for a set of samples.
	 * @param samples
	 */
	private static void setBamBrowsers(ArrayList <Tuple<String, String>> samples){
		if (bamBrowsers == null){
			bamBrowsers = new HashMap <String, BAMBrowser> ();
		}
		for (Tuple <String, String> t: samples){
			if (bamBrowsers.containsKey(t.get_first())){
				continue;
			}
			bamBrowsers.put(t.get_first(), BAMBrowser.getInstance(LB,	t.get_second(),	t.get_second()+BAMBrowser.INDEX_EXTENTION, null, null));
		}
		
	}
	
	/**
	 * returns the number of the samples that contain the SNP
	 * @param samples //Tuple <libraryName, bamFile>
	 * @param chromosome
	 * @param pos
	 * @param obs
	 * @param minObsRatio //minimum ratio of read with observed base to call the sample has the SNV/
	 * @return
	 */
	public static int SamplesWithVariation(ArrayList <Tuple<String, String>> samples, String chromosome, int pos, char obs, double minObsRatio){
		if (bamBrowsers == null){
			setBamBrowsers(samples);
		}
		int samplesWithSNV = 0;
		for (Tuple <String, String> t: samples){
			BAMBrowser bb =bamBrowsers.get(t.get_first()); 
			if (bb != null){
				Tuple <Integer, Integer> obsCount = bb.getSNP_NonSnpCoverage(chromosome, pos, obs);
				if (obsCount.get_first()/(double)(obsCount.get_first() + obsCount.get_second()) > minObsRatio){
					samplesWithSNV ++;
				}
			} 
		}
		return samplesWithSNV;
	}
}
