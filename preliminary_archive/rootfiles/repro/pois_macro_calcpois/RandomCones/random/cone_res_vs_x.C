#ifdef __CLING__
#pragma cling optimize(0)
#endif
void cone_res_vs_x()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:24:22 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-17.6,-0.01999066,99.73333,5.397893);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t Graph0_fx1007[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph0_fy1007[9] = { 4.765806, 4.31279, 3.662549, 2.973468, 2.431756, 1.975516, 1.603617, 1.326635, 1.153884 };
   Double_t Graph0_fex1007[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph0_fey1007[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   TGraphErrors *gre = new TGraphErrors(9,Graph0_fx1007,Graph0_fy1007,Graph0_fex1007,Graph0_fey1007);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(21);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph01007 = new TH1F("Graph_Graph01007","Graph",100,0,88);
   Graph_Graph01007->SetMinimum(0.7926918);
   Graph_Graph01007->SetMaximum(5.126998);
   Graph_Graph01007->SetDirectory(nullptr);
   Graph_Graph01007->SetStats(0);
   Graph_Graph01007->SetLineWidth(2);
   Graph_Graph01007->SetMarkerStyle(20);
   Graph_Graph01007->SetMarkerSize(1.2);
   Graph_Graph01007->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph01007->GetXaxis()->SetNdivisions(505);
   Graph_Graph01007->GetXaxis()->SetLabelFont(42);
   Graph_Graph01007->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01007->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01007->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01007->GetXaxis()->SetTitleFont(42);
   Graph_Graph01007->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph01007->GetYaxis()->SetLabelFont(42);
   Graph_Graph01007->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01007->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01007->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01007->GetYaxis()->SetTitleFont(42);
   Graph_Graph01007->GetZaxis()->SetLabelFont(42);
   Graph_Graph01007->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01007->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01007->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01007->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01007);
   
   gre->Draw("ap");
   
   Double_t Graph0_fx1008[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph0_fy1008[9] = { 4.765806, 4.31279, 3.662549, 2.973468, 2.431756, 1.975516, 1.603617, 1.326635, 1.153884 };
   Double_t Graph0_fex1008[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph0_fey1008[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Graph0_fx1008,Graph0_fy1008,Graph0_fex1008,Graph0_fey1008);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(21);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph01008 = new TH1F("Graph_Graph01008","Graph",100,0,88);
   Graph_Graph01008->SetMinimum(0.7926918);
   Graph_Graph01008->SetMaximum(5.126998);
   Graph_Graph01008->SetDirectory(nullptr);
   Graph_Graph01008->SetStats(0);
   Graph_Graph01008->SetLineWidth(2);
   Graph_Graph01008->SetMarkerStyle(20);
   Graph_Graph01008->SetMarkerSize(1.2);
   Graph_Graph01008->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph01008->GetXaxis()->SetNdivisions(505);
   Graph_Graph01008->GetXaxis()->SetLabelFont(42);
   Graph_Graph01008->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01008->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01008->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01008->GetXaxis()->SetTitleFont(42);
   Graph_Graph01008->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph01008->GetYaxis()->SetLabelFont(42);
   Graph_Graph01008->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01008->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01008->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01008->GetYaxis()->SetTitleFont(42);
   Graph_Graph01008->GetZaxis()->SetLabelFont(42);
   Graph_Graph01008->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01008->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01008->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01008->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01008);
   
   gre->Draw("p ");
   
   Double_t Graph1_fx1009[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph1_fy1009[9] = { 4.958985, 4.477394, 3.765888, 3.028489, 2.457896, 1.987096, 1.608379, 1.332689, 1.170347 };
   Double_t Graph1_fex1009[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph1_fey1009[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Graph1_fx1009,Graph1_fy1009,Graph1_fex1009,Graph1_fey1009);
   gre->SetName("Graph1");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   ci = TColor::GetColor("#0000ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(22);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph11009 = new TH1F("Graph_Graph11009","Graph",100,0,88);
   Graph_Graph11009->SetMinimum(0.7914829);
   Graph_Graph11009->SetMaximum(5.337849);
   Graph_Graph11009->SetDirectory(nullptr);
   Graph_Graph11009->SetStats(0);
   Graph_Graph11009->SetLineWidth(2);
   Graph_Graph11009->SetMarkerStyle(20);
   Graph_Graph11009->SetMarkerSize(1.2);
   Graph_Graph11009->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph11009->GetXaxis()->SetNdivisions(505);
   Graph_Graph11009->GetXaxis()->SetLabelFont(42);
   Graph_Graph11009->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph11009->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph11009->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph11009->GetXaxis()->SetTitleFont(42);
   Graph_Graph11009->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph11009->GetYaxis()->SetLabelFont(42);
   Graph_Graph11009->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph11009->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph11009->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph11009->GetYaxis()->SetTitleFont(42);
   Graph_Graph11009->GetZaxis()->SetLabelFont(42);
   Graph_Graph11009->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph11009->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph11009->GetZaxis()->SetTitleOffset(1);
   Graph_Graph11009->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph11009);
   
   gre->Draw("p ");
   
   Double_t Graph1_fx1010[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph1_fy1010[9] = { 4.958985, 4.477394, 3.765888, 3.028489, 2.457896, 1.987096, 1.608379, 1.332689, 1.170347 };
   Double_t Graph1_fex1010[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph1_fey1010[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Graph1_fx1010,Graph1_fy1010,Graph1_fex1010,Graph1_fey1010);
   gre->SetName("Graph1");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   ci = TColor::GetColor("#0000ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(22);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph11010 = new TH1F("Graph_Graph11010","Graph",100,0,88);
   Graph_Graph11010->SetMinimum(0.7914829);
   Graph_Graph11010->SetMaximum(5.337849);
   Graph_Graph11010->SetDirectory(nullptr);
   Graph_Graph11010->SetStats(0);
   Graph_Graph11010->SetLineWidth(2);
   Graph_Graph11010->SetMarkerStyle(20);
   Graph_Graph11010->SetMarkerSize(1.2);
   Graph_Graph11010->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph11010->GetXaxis()->SetNdivisions(505);
   Graph_Graph11010->GetXaxis()->SetLabelFont(42);
   Graph_Graph11010->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph11010->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph11010->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph11010->GetXaxis()->SetTitleFont(42);
   Graph_Graph11010->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph11010->GetYaxis()->SetLabelFont(42);
   Graph_Graph11010->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph11010->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph11010->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph11010->GetYaxis()->SetTitleFont(42);
   Graph_Graph11010->GetZaxis()->SetLabelFont(42);
   Graph_Graph11010->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph11010->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph11010->GetZaxis()->SetTitleOffset(1);
   Graph_Graph11010->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph11010);
   
   gre->Draw("p ");
   
   Double_t Graph2_fx1011[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph2_fy1011[9] = { 4.760086, 4.343077, 3.782544, 3.114327, 2.567826, 2.080083, 1.674147, 1.346345, 1.117035 };
   Double_t Graph2_fex1011[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph2_fey1011[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Graph2_fx1011,Graph2_fy1011,Graph2_fex1011,Graph2_fey1011);
   gre->SetName("Graph2");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   ci = TColor::GetColor("#00ffff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(23);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph21011 = new TH1F("Graph_Graph21011","Graph",100,0,88);
   Graph_Graph21011->SetMinimum(0.7527301);
   Graph_Graph21011->SetMaximum(5.124391);
   Graph_Graph21011->SetDirectory(nullptr);
   Graph_Graph21011->SetStats(0);
   Graph_Graph21011->SetLineWidth(2);
   Graph_Graph21011->SetMarkerStyle(20);
   Graph_Graph21011->SetMarkerSize(1.2);
   Graph_Graph21011->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph21011->GetXaxis()->SetNdivisions(505);
   Graph_Graph21011->GetXaxis()->SetLabelFont(42);
   Graph_Graph21011->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph21011->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph21011->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph21011->GetXaxis()->SetTitleFont(42);
   Graph_Graph21011->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph21011->GetYaxis()->SetLabelFont(42);
   Graph_Graph21011->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph21011->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph21011->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph21011->GetYaxis()->SetTitleFont(42);
   Graph_Graph21011->GetZaxis()->SetLabelFont(42);
   Graph_Graph21011->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph21011->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph21011->GetZaxis()->SetTitleOffset(1);
   Graph_Graph21011->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph21011);
   
   gre->Draw("p ");
   
   Double_t Graph2_fx1012[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph2_fy1012[9] = { 4.760086, 4.343077, 3.782544, 3.114327, 2.567826, 2.080083, 1.674147, 1.346345, 1.117035 };
   Double_t Graph2_fex1012[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph2_fey1012[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Graph2_fx1012,Graph2_fy1012,Graph2_fex1012,Graph2_fey1012);
   gre->SetName("Graph2");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   ci = TColor::GetColor("#00ffff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(23);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph21012 = new TH1F("Graph_Graph21012","Graph",100,0,88);
   Graph_Graph21012->SetMinimum(0.7527301);
   Graph_Graph21012->SetMaximum(5.124391);
   Graph_Graph21012->SetDirectory(nullptr);
   Graph_Graph21012->SetStats(0);
   Graph_Graph21012->SetLineWidth(2);
   Graph_Graph21012->SetMarkerStyle(20);
   Graph_Graph21012->SetMarkerSize(1.2);
   Graph_Graph21012->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph21012->GetXaxis()->SetNdivisions(505);
   Graph_Graph21012->GetXaxis()->SetLabelFont(42);
   Graph_Graph21012->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph21012->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph21012->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph21012->GetXaxis()->SetTitleFont(42);
   Graph_Graph21012->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph21012->GetYaxis()->SetLabelFont(42);
   Graph_Graph21012->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph21012->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph21012->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph21012->GetYaxis()->SetTitleFont(42);
   Graph_Graph21012->GetZaxis()->SetLabelFont(42);
   Graph_Graph21012->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph21012->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph21012->GetZaxis()->SetTitleOffset(1);
   Graph_Graph21012->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph21012);
   
   gre->Draw("p ");
   
   TLegend *leg = new TLegend(0.18,0.5,0.35,0.7,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("Graph0","Area","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#ff0000");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1.5);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Graph1","Multiplicity","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#0000ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(22);
   entry->SetMarkerSize(1.5);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Graph2","Iterative","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#00ffff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(23);
   entry->SetMarkerSize(1.5);
   entry->SetTextFont(42);
   leg->Draw();
   TLatex *   tex = new TLatex(0.18,0.89,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.18,0.84,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
