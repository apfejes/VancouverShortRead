package src.lib.ioInterfaces;


/**
 * Utilities specific for the processing of Eland Files.
 * @author afejes
 * @version $Revision: 3218 $
 */
public class ElandExtUtilities {

	private ElandExtUtilities() {}

	public static String parse_mismatches(String Sequence, char[] match_info) {
		StringBuffer alnseq = new StringBuffer(Sequence);
		String shift = "";
		int curr_pos = 0;
		for (int i = 0; i <match_info.length; i++){
			if (!Character.isDigit(match_info[i])) {
				if (match_info[i]=='^') {
					int offset = 0;
					while (match_info[i]!='$') {
						// ESCA-JAVA0119: this variable must increment within the loop to correctly parse the indels.
						i++;
						alnseq.insert(curr_pos+offset, match_info[i]);
						offset++;
					}
				}

				if (!shift.equals("")) {
					curr_pos += Integer.parseInt(shift); 
				}
				alnseq.setCharAt(curr_pos, match_info[i]);
				curr_pos++;
				shift = "";
			} else {
				//is not base
				shift += match_info[i];
			}
		}
		return alnseq.toString();
	}



	public static String undo_parse_mismatches(String Sequence, String alinseq) /*char[] match_info)*/ {

		StringBuffer s = new StringBuffer();
		int lastwrite = 0;
		for (int x = 0; x < Sequence.length(); x++) {
			if (Sequence.charAt(x) != alinseq.charAt(x)) {
				int pos = x-lastwrite;
				s.append( ((pos == 0) ? "" : String.valueOf(pos)) + alinseq.charAt(x));
				lastwrite = x+1;
			}
		}
		s.append(Sequence.length()-lastwrite);
		return s.toString();
	}

}
