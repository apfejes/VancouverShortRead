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

public class SomaticVariationAnnotationRecordItr implements VariationAnnotationItrInterface, Iterator<VariationAnnotationRecord> {

	private static Log_Buffer LB;
	private ArrayList <VariationAnnotationRecord> buffer;
	private FileIn fileHandler;
	private long lineNumber;
	private String header;
	private String inputFile;
	public SomaticVariationAnnotationRecordItr(Log_Buffer LB, String file){
		SomaticVariationAnnotationRecordItr.LB = LB;
		buffer = new ArrayList <VariationAnnotationRecord> ();
		fileHandler = new FileIn (LB, file, "", false);
		lineNumber = 0;
		header = null;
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
			line = line[0].split("\t", -1);
			/**
			#type   chr     id      start   end     variation allele        reference       variation_type  number of cancer samples with variation number of normal samples with variation samples with variation  notes   annotation_records[annotation_id:chromosome|start|end:annotation_type:display_id,...]
			D       20      23006116        24179   24180                   unknown 2       0       HS2974          1633196:20|16350|25296:GENE:DEFB125     1708205:20|16409|24644:FIRST_INTRON:DEFB125     5732423:20|8025|197250:HISTONE:.
			S       20      207850762       24904   24904   C       A       nsyn    1       0       A04044          292236:20|24645|25296:EXON:DEFB125__2   663861:20|24646|25296:EXON:ENST00000382410 
			 */
			if (line.length < VariationRecord.getElementsCount()){
				LB.error("error in annotated somatic variation format: expecting at least " + VariationRecord.getElementsCount() + " fields seeing " + line.length + " in line " + lineNumber );
				LB.error(Utils.stringArrayToString(line, "\t"));
				LB.die();
			}
			int varTypeIndex = VariationRecord.getIndexVarType();
			SNP_TYPE st = SNP_TYPE.UNKNOWN;
			if (line[varTypeIndex].toLowerCase().equals("nc")){
				st = SNP_TYPE.NON_CODING;
			} else if (line[varTypeIndex].toLowerCase().equals("syn")){
				st = SNP_TYPE.SYNOUNYMOUS;
			} else if (line[varTypeIndex].toLowerCase().equals("nsyn")){
				st = SNP_TYPE.NON_SYNOUNYMOUS;
			}
			VariationRecord vr = new VariationRecord(line[VariationRecord.getIndexType()].charAt(0), line[VariationRecord.getIndexChr()], Integer.valueOf(line[VariationRecord.getIndexId()]),					
					Integer.valueOf(line[VariationRecord.getIndexStart()]), Integer.valueOf(line[VariationRecord.getIndexEnd()]), line[VariationRecord.getIndexVarObs()], 
					line[VariationRecord.getIndexRefObs()], line[VariationRecord.getIndexSamples()], 
					st, Integer.valueOf(line[VariationRecord.getIndexCancer()]), Integer.valueOf(line[VariationRecord.getIndexNormal()]), line[VariationRecord.getIndexNotes()]);
			
			ArrayList <AnnotationSummary> annList = new ArrayList <AnnotationSummary> ();
			for (int k=VariationRecord.getElementsCount(); k<line.length; k++) {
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
		return header;
	}

	@Override
	public Iterator<VariationAnnotationRecord> iterator() {
		// TODO Auto-generated method stub
		return new SomaticVariationAnnotationRecordItr(LB, inputFile);
	}

	@Override
	public void remove() {
		// TODO Auto-generated method stub
		
	}

}
