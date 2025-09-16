package src.projects.MutationAnalysis.Iterators;

import java.util.ArrayList;
import java.util.Iterator;

import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.MutationAnalysis.objects.AnnotationSummary;
import src.projects.MutationAnalysis.objects.VariationAnnotationRecord;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.VariationRecord;

public class BasicVariationAnnotationRecordItr implements VariationAnnotationItrInterface, Iterator<VariationAnnotationRecord> {

	private static Log_Buffer LB;
	private ArrayList <VariationAnnotationRecord> buffer;
	private FileIn fileHandler;
	private long lineNumber;
	private String header;
	private String inputFile;
	public BasicVariationAnnotationRecordItr(Log_Buffer LB, String file){
		BasicVariationAnnotationRecordItr.LB = LB;
		buffer = new ArrayList <VariationAnnotationRecord> ();
		fileHandler = new FileIn (LB, file, "\t", true);
		lineNumber = 0;
		inputFile = file;
		
	}

	@Override
	public boolean hasNext() {
		if (buffer.size() > 0){
			return true;
		}
		
		VariationAnnotationRecord vr = next();
		if (vr == null){
			return false;
		}
		
		buffer.add(vr);
		return true;
	}

	@Override
	public VariationAnnotationRecord next() {
		if (buffer.size() > 0){
			VariationAnnotationRecord vr = buffer.get(0);
			buffer.remove(0);
			return vr;
		}
		
		//read the next variation;
		String line [];
		while ((line = fileHandler.get_next())!=null){
			lineNumber ++;
			if (line[0].startsWith("#")){
				header = Utils.stringArrayToString(line, "\t");
				continue;
			}
			/**
			 * basic format
			#type   #chr    position        alt     canonical       mutated_libs    mutated_libs_num        id:chr|start|end:name:displayId
			S       1       -1      109     109     T       A       A01972,A01428   2               5499862:1|51|504:TFBS:ZBTB33			 */
			
			if (line.length < 10){
				LB.error("error in basic format, expecting 9 fields or more, seeing: " + line.length + " in line " + lineNumber );
				LB.die();
			}
			SNP_TYPE st = SNP_TYPE.UNKNOWN;
			if (line[9].toLowerCase().equals("nc")){
				st = SNP_TYPE.NON_CODING;
			} else if (line[9].toLowerCase().equals("syn")){
				st = SNP_TYPE.SYNOUNYMOUS;
			} else if (line[9].toLowerCase().equals("nsyn")){
				st = SNP_TYPE.NON_SYNOUNYMOUS;
			}

			VariationRecord vr = new VariationRecord(line[0].charAt(0), line[1], Integer.valueOf(line[2]), Integer.valueOf(line[3]), Integer.valueOf(line[4]), 
					line[5], line[6], line[7], st, -1, -1, "");
			ArrayList <AnnotationSummary> annList = new ArrayList <AnnotationSummary> ();
			for (int k=10; k<line.length; k++) {
				if (line[k].length() < 1) {
					continue;
				}
				//id + ":" + chr +"|" + start + "|" + end + ":" + name + ":" + displayId
				String [] anItem = line[k].split(":");
				int id = Integer.valueOf(anItem[0]);
				String [] range = anItem[1].split("\\|");
				String chr = range[0];
				int start = Integer.valueOf(range[1]);
				int end = Integer.valueOf(range[2]);
				String name = anItem[2];
				String displayId = "";
				/**
				 * some displayId's contain ':'
				 */
				for (int j=3;j<anItem.length;j++) {
					if (displayId.length() == 0) {
						displayId = anItem[j];
					} else {
						displayId += ":" + anItem[j];
					}
				}
				annList.add(new AnnotationSummary (id, chr, start, end, name, displayId));
			}
			return new VariationAnnotationRecord(vr, annList);
		}
		fileHandler.close();
		return null;
	}

	public void close(){
		fileHandler.close();
	}

	@Override
	public String getHeader() {
		// TODO Auto-generated method stub
		return header;
	}

	@Override
	public Iterator<VariationAnnotationRecord> iterator() {
		// TODO Auto-generated method stub
		return new BasicVariationAnnotationRecordItr(LB, inputFile);
	}

	@Override
	public void remove() {
		// TODO Auto-generated method stub
		
	}

}
