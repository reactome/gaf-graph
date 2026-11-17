package org.reactome.release;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.gk.model.ReactomeJavaConstants;
import org.reactome.curation.model.SimpleInstance;

import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.IOException;
import java.nio.file.*;
import java.time.Instant;
import java.time.ZoneId;
import java.time.format.DateTimeFormatter;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;
import java.util.zip.GZIPOutputStream;

import static org.reactome.release.AnnotationBuilder.getDateForGOALine;
import static org.reactome.release.GOAGeneratorConstants.GOA_FILENAME;
import static org.reactome.release.GOAGeneratorConstants.REACTOME_STRING;

/**
 * Generates gene_association.reactome file from all curated ReactionlikeEvents in the database.
 * @author jcook
 * @author jweiser
 */
public class Main {

    private static final Logger logger = LogManager.getLogger();

    public static void main(String[] args) throws Exception {
        int releaseNumber = Integer.parseInt(args[0]);
        execute(releaseNumber);
    }

    /**
     * This is called from the org.reactome.release.Main DownloadDirectory class.
     * @param releaseNumber -- Reactome release version number
     * @throws Exception -- General exception. Exception types are MySQLAdaptor or IO exceptions.
     */
    public static void execute(int releaseNumber) throws Exception {
        CuratorToolAPI curatorToolAPI = null;
        try {
            logger.info("Generating GO annotation file: gene_association.reactome");

            curatorToolAPI = new CuratorToolAPI();


            Set<String> goaLines = new LinkedHashSet<>();

            List<SimpleInstance> reactionInstances = curatorToolAPI.getReactionLikeEvents();
            System.out.println("Total ReactionLikeEvents " + reactionInstances.size());
            int reactionsProcessed = 0;
            for (SimpleInstance reactionInst : reactionInstances) {
                System.out.println("Processing ReactionLikeEvent " + getExtendedDisplayName(reactionInst));
                reactionInst = curatorToolAPI.inflate(reactionInst);
                // Only finding GO accessions from curated ReactionlikeEvents
                if (!isInferred(reactionInst, curatorToolAPI)) {
                    logger.info("Creating GO annotations for " + reactionInst);

                    goaLines.addAll(new CellularComponentAnnotationBuilder(curatorToolAPI).processCellularComponents(reactionInst));
                    goaLines.addAll(new MolecularFunctionAnnotationBuilder(curatorToolAPI).processMolecularFunctions(reactionInst));
                    goaLines.addAll(new BiologicalProcessAnnotationBuilder(curatorToolAPI).processBiologicalFunctions(reactionInst));
                }

                if (++reactionsProcessed % 1000 == 0) {
                    System.out.println("Processed " + reactionsProcessed + " out of " + reactionInstances.size());
                }
            }

            writeGOAFile(goaLines, releaseNumber);
            moveFile(GOA_FILENAME + ".gz", releaseNumber + "/");
            logger.info("Finished generating gene_association.reactome");
        } finally {
            if (curatorToolAPI != null) {
                curatorToolAPI.close();
            }
        }
    }

    private static String getExtendedDisplayName(SimpleInstance reactionInst) {
        return String.format("%s (%d)", reactionInst.getDisplayName(), reactionInst.getDbId());
    }

    private static boolean isInferred(SimpleInstance reactionInst, CuratorToolAPI curatorToolAPI) throws Exception {
        return isElectronicallyInferred(reactionInst) || isManuallyInferred(reactionInst, curatorToolAPI);
    }

    private static boolean isManuallyInferred(SimpleInstance reactionInst, CuratorToolAPI curatorToolAPI) throws Exception {
        List<SimpleInstance> sourceReactions = curatorToolAPI.getReferrers(reactionInst, ReactomeJavaConstants.inferredTo);
        return sourceReactions != null && !sourceReactions.isEmpty();
    }

    private static boolean isElectronicallyInferred(SimpleInstance reactionInst) {
        return reactionInst.getAttribute(ReactomeJavaConstants.evidenceType) != null;
    }

    /**
     * Iterates through the lines in the 'goaLines' list, retrieves the date associated with that line and also adds
     * the 'Reactome' column before adding it to the gene_association.reactome file.
     * @param goaLines Gene Association File annotation lines to write to the file
     * @param releaseNumber -- Reactome release version number
     * @throws IOException -- File writing/reading exceptions.
     */
    private static void writeGOAFile(Set<String> goaLines, int releaseNumber) throws IOException {
        Path goaFilepath = Paths.get(GOA_FILENAME);

        Files.deleteIfExists(goaFilepath);
        Files.createFile(goaFilepath);

        writeHeader(goaFilepath, releaseNumber);

        List<String> lines = goaLines.stream().sorted().map(
            line -> String.join("\t", line, getDateForGOALine(line), REACTOME_STRING, "","")
        ).collect(Collectors.toList());

        Files.write(goaFilepath, lines, StandardOpenOption.APPEND);

        gzipGOAFile(goaFilepath);
    }


    private static void writeHeader(Path goaFilepath, int releaseNumber) throws IOException {
        final String gafHeader = String.join(System.lineSeparator(),
            "!gaf-version: 2.2",
            "!generated-by: Reactome",
            "!date-generated: " + getCurrentDateAsYYYYMMDD(),
            "!Project-release: Version " + releaseNumber
        ).concat(System.lineSeparator());

        Files.write(goaFilepath, gafHeader.getBytes(), StandardOpenOption.APPEND);
    }

    /**
     * Gzips gene_association.reactome file
     * @param goaFilePath Path to the unzipped gene_association.reactome file
     * @throws IOException -- File writing/reading exceptions.
     */
    private static void gzipGOAFile(Path goaFilePath) throws IOException {
        Path goaGzipFilePath = Paths.get(goaFilePath.toAbsolutePath().toString() + ".gz");
        try (
        GZIPOutputStream gzipOutputStream = new GZIPOutputStream(new FileOutputStream(goaGzipFilePath.toFile()));
        FileInputStream fileInputStream = new FileInputStream(goaFilePath.toFile())
        ) {
            byte[] buffer = new byte[1024];
            int length;
            while ((length = fileInputStream.read(buffer)) != -1) {
                gzipOutputStream.write(buffer, 0, length);
            }
        }
    }

    private static void moveFile(String sourceFile, String targetDirectory) throws IOException {
        Files.move(Paths.get(sourceFile), Paths.get(targetDirectory, sourceFile), StandardCopyOption.REPLACE_EXISTING);
    }

    /**
     * Returns the current (today's) date in the format YYYYMMDD (e.g. 20210322)
     * @return Today's date as a String formatted as YYYYMMDD
     */
    private static String getCurrentDateAsYYYYMMDD() {
        return Instant.now().atZone(ZoneId.systemDefault()).format(DateTimeFormatter.ofPattern("yyyy-MM-dd"));
    }
}
