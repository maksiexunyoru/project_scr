package main

import (
	"bufio"
	"fmt"
	"os"
	"strings"
)

func calculateGC(content string) float64 {
	var gcCount int
	for _, nucleotide := range content {
		if nucleotide == 'G' || nucleotide == 'C' {
			gcCount++
		}
	}
	return (float64(gcCount) / float64(len(content))) * 100
}

// dummyDepthCalculation is a placeholder for your actual depth calculation logic.
// Replace this with your own depth calculation.
func dummyDepthCalculation(sequence string) float64 {
	// Implement your depth calculation here.
	return float64(len(sequence)) // This is just a dummy example.
}

func main() {
	if len(os.Args) < 3 {
		fmt.Println("Usage: go run calculate_gc_depth.go <input_file> <output_file.csv>")
		os.Exit(1)
	}

	inputFile, err := os.Open(os.Args[1])
	if err != nil {
		panic(err)
	}
	defer inputFile.Close()

	outputFile, err := os.Create(os.Args[2])
	if err != nil {
		panic(err)
	}
	defer outputFile.Close()

	writer := bufio.NewWriter(outputFile)
	defer writer.Flush()

	scanner := bufio.NewScanner(inputFile)
	var seqBuilder strings.Builder
	for scanner.Scan() {
		line := scanner.Text()
		if strings.HasPrefix(line, ">") || strings.HasPrefix(line, "@") {
			if seqBuilder.Len() > 0 {
				gcContent := calculateGC(seqBuilder.String())
				depth := dummyDepthCalculation(seqBuilder.String())
				writer.WriteString(fmt.Sprintf("%f,%f\n", gcContent, depth))
				seqBuilder.Reset()
			}
		} else {
			seqBuilder.WriteString(line)
		}
	}
	// Handle the last sequence
	if seqBuilder.Len() > 0 {
		gcContent := calculateGC(seqBuilder.String())
		depth := dummyDepthCalculation(seqBuilder.String())
		writer.WriteString(fmt.Sprintf("%f,%f\n", gcContent, depth))
	}

	if err := scanner.Err(); err != nil {
		panic(err)
	}
}
