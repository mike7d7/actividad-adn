# ---------Definición de funciones---------
# Inciso 1
generateDNA <- function(size) {
  namelist<-c("A", "T", "C", "G", "-", "N")
  chars <- sample(namelist, size, TRUE, c(24.5, 24.5, 24.5, 24.5, 1, 1))
  # single_string <- paste(chars, collapse = "")
}

# Inciso 2
tamano <- function(DNA){
  tam = length(DNA)
}

# Inciso 3
analizar_dna <- function(secuencia) {
  letras <- c("A", "T", "C", "G")
  total <- length(secuencia)
  
  for (letra in letras){
    conteo <- sum(secuencia == letra)
    porcentaje <- (conteo / total) * 100 
    cat(letra, ":", porcentaje, "%\n")
  }
}

# Inciso 4
# https://bio.libretexts.org/Bookshelves/Introductory_and_General_Biology/Biology_(Kimball)/06:_Gene_Expression/6.02:_The_Transcription_of_DNA_into_RNA
transcripcion <- function(DNA, tam){
  for (i in 1:tam) {
    if(DNA[i] == "A"){
      DNA[i] <- "U"
    } else if(DNA[i] == "T"){
      DNA[i] <- "A"
    } else if(DNA[i] == "C"){
      DNA[i] <- "G"
    } else if(DNA[i] == "G"){
      DNA[i] <- "C"
    }
  }
  return(DNA)
}

# Inciso 5
sequence_protein <- function(rna) {
  if("N" %in% rna || "-" %in% rna){
    return(NULL)
  }
  codones <- list()
  for (i in 0:(length(rna)/3-1)) {
    codon <- c()
    codon <- rna[(3*i+1):(3*(i+1))]
    codones[[i+1]] <- codon
  }
  codones_traducidos = c(
    UUU = "Phe", UUC = "Phe", UUA = "Leu", UUG = "Leu",
    UCU = "Ser", UCC = "Ser", UCA = "Ser", UCG = "Ser",
    UAU = "Tyr", UAC = "Tyr", UAA = "Stop", UAG = "Stop",
    UGU = "Cys", UGC = "Cys", UGA = "Stop", UGG = "Trp",
    
    CUU = "Leu", CUC = "Leu", CUA = "Leu", CUG = "Leu",
    CCU = "Pro", CCC = "Pro", CCA = "Pro", CCG = "Pro",
    CAU = "His", CAC = "His", CAA = "Gln", CAG = "Gln",
    CGU = "Arg", CGC = "Arg", CGA = "Arg", CGG = "Arg",
    
    AUU = "Ile", AUC = "Ile", AUA = "Ile", AUG = "Met",
    ACU = "Thr", ACC = "Thr", ACA = "Thr", ACG = "Thr",
    AAU = "Asn", AAC = "Asn", AAA = "Lys", AAG = "Lys",
    AGU = "Ser", AGC = "Ser", AGA = "Arg", AGG = "Arg",
    
    GUU = "Val", GUC = "Val", GUA = "Val", GUG = "Val",
    GCU = "Ala", GCC = "Ala", GCA = "Ala", GCG = "Ala",
    GAU = "Asp", GAC = "Asp", GAA = "Glu", GAG = "Glu",
    GGU = "Gly", GGC = "Gly", GGA = "Gly", GGG = "Gly"
  )
  
  # Preallocate string vector
  # https://stackoverflow.com/a/22235924
  aminoacidos = character(length(codones))
  for (i in 1:(length(codones))) {
    index <- paste(codones[[i]], collapse = "")
    aminoacidos[i] <- c(codones_traducidos[index])
  }
  stop_index <- match("Stop", aminoacidos)
  if (is.na(stop_index)) {
    print("Advertencia: la secuencia no tiene codón de 'Stop' se continuará hasta que termine la secuencia.")
  } else {
    aminoacidos = aminoacidos(1:stop_index)
  }
  return(aminoacidos)
}

# Inciso 6
invertir_hebra <- function(hebra_directa) {
  return(rev(hebra_directa))
}

# Inciso 7
complementar_hebra <- function(hebra_directa) {
  pares <- list(A = "T", T = "A", G = "C", C = "G")
  hebra_complementaria <- character(length(hebra_directa))
  for (i in 1:length(hebra_directa)) {
    hebra_complementaria[i] <- pares[[hebra_directa[[i]]]]
  }
  return(hebra_complementaria)
}

#---------Código principal---------
# Inciso 1
dna <- generateDNA(9)
dna

# Inciso 2
dna_size <- tamano(dna)

# Inciso 3
analizar_dna(dna)

# Inciso 4
rna <- transcripcion(dna, dna_size)
print(rna)

# Inciso 5
proteinas <- sequence_protein(rna)
if (!is.null(proteinas)) {
  print(proteinas)
} else {
  print("No se pudieron traducir los codones debido a información faltante (presencia de '-' o de 'N' en secuencia).")
}

# Inciso 6
hebra_inversa <- invertir_hebra(dna)
print(hebra_inversa)

# Inciso 7
hebra_complementaria <- complementar_hebra(dna)
print(hebra_complementaria)

# Inciso 8
hebra_complementaria_inversa <- invertir_hebra(hebra_complementaria)
print(hebra_complementaria_inversa)