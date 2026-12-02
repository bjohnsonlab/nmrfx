package org.nmrfx.structure.rna;

import ai.onnxruntime.OnnxTensor;
import ai.onnxruntime.OrtEnvironment;
import ai.onnxruntime.OrtSession;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import ai.onnxruntime.*;
import org.junit.Test;
import org.nmrfx.structure.rna.thermo.RnaPartition;

public class OnnxTest {
    int nCols = 512;
    String rnaTokens = "AUGC";

    record bpp(long[][] index, float[][] probs){}
    record input(long[][] seq, long[] length, long[] starts){}

    bpp loadBppFile(String testFile) {
        try (BufferedReader reader = new BufferedReader(new FileReader(testFile))) {
            String line;
            List<long[]> allIndices = new ArrayList<>();
            List<float[]> allProbs = new ArrayList<>();
            int maxLen = 0;
            while ((line = reader.readLine()) != null) {
                String[] items = line.split(";");
                String[] values = items[1].strip().split(",");
                float[] probs = new float[values.length/3];
                long[] indices = new long[values.length/3];

                for (int i = 0; i < values.length - 2; i += 3) {
                    int j = Integer.parseInt(values[i]);
                    int k = Integer.parseInt(values[i+1]);
                    probs[i/3] = Float.parseFloat(values[i+2]);
                    indices[i/3] = (long) j * nCols + k;
                }
                if (probs.length > maxLen) {maxLen = probs.length;}
                allProbs.add(probs);
                allIndices.add(indices);
                break;
            }
            long[][] indexArr = allIndices.toArray(new long[0][]);
            float[][] probArr = allProbs.toArray(new float[0][]);
            for (int r = 0; r < allIndices.size(); r++) {
                indexArr[r] = Arrays.copyOf(indexArr[r], maxLen);
                probArr[r] = Arrays.copyOf(probArr[r], maxLen);
            }
            return new OnnxTest.bpp(indexArr, probArr);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    input loadInputs(String inputFile) {
        try (BufferedReader reader = new BufferedReader(new FileReader(inputFile))) {
            String line;
            List<long[]> sequences = new ArrayList<>();
            List<Long> lengths = new ArrayList<>();
            while ((line = reader.readLine()) != null) {
                String[] items = line.split(";");
                String seq = items[0];
                RnaPartition.PairEnergyResult pairEnergyResult = RnaPartition.fold(seq);
                List<BasePairProbability> basePairProbabilities = pairEnergyResult.pairs(1.0e-3);
                System.out.println(basePairProbabilities);
                long[] tokenized = new long[nCols];
                for (int i = 0; i < seq.length(); i++) {
                    tokenized[i] = rnaTokens.indexOf(seq.charAt(i)) + 2;
                }
                sequences.add(tokenized);
                lengths.add((long) seq.length());
                break;
            }
            long[][] seqArr = sequences.toArray(new long[0][0]);
            long[] lenArr = lengths.stream().mapToLong(Long::intValue).toArray();
            return new OnnxTest.input(seqArr, lenArr, new long[lenArr.length]);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    @Test
    public void OnnxPredict() throws OrtException, FileNotFoundException {
        OrtEnvironment env = OrtEnvironment.getEnvironment();
        var baseSession = env.createSession("/Users/brucejohnson/nmrfx_models/baseModel.onnx", new OrtSession.SessionOptions());
        var ftSession = env.createSession("/Users/brucejohnson/nmrfx_models/finetuneModel.onnx", new OrtSession.SessionOptions());

        input inputs = loadInputs("/Users/brucejohnson/Development/rnass/samples/PDB.test");
        bpp bppValues = loadBppFile("/Users/brucejohnson/Development/rnass/samples/PDB.test.bpp");

        var seqInput = OnnxTensor.createTensor(env, inputs.seq);
        var lenInput = OnnxTensor.createTensor(env, inputs.length);
        var startsInput = OnnxTensor.createTensor(env, inputs.starts);
        var bppIndex = OnnxTensor.createTensor(env, bppValues.index);
        var bppProb = OnnxTensor.createTensor(env, bppValues.probs);

        var baseInput = Map.of("input_ids", seqInput);

        try(var output = baseSession.run(baseInput)) {
            var ftInputs = Map.of(
                    "encoded_tokens", OnnxTensor.createTensor(env, output.get(0).getValue()),
                    "seq", seqInput,
                    "len", lenInput,
                    "starts", startsInput,
                    "bpp_index", bppIndex,
                    "bpp_value", bppProb);
            try( var pred = ftSession.run(ftInputs)){
                float[][] prediction = (float[][]) pred.get(0).getValue();
            }
        }
    }
}