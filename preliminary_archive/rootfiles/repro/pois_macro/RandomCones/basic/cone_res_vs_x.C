#ifdef __CLING__
#pragma cling optimize(0)
#endif
void cone_res_vs_x()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:30:09 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-17.6,-0.189433,99.73333,6.585574);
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
   
   Double_t Graph0_fx1001[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph0_fy1001[9] = { 5.795156, 5.462688, 4.887656, 4.056227, 3.289817, 2.563622, 1.998044, 1.56113, 1.278485 };
   Double_t Graph0_fex1001[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph0_fey1001[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   TGraphErrors *gre = new TGraphErrors(9,Graph0_fx1001,Graph0_fy1001,Graph0_fex1001,Graph0_fey1001);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(21);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph01001 = new TH1F("Graph_Graph01001","Graph",100,0,88);
   Graph_Graph01001->SetMinimum(0.826818);
   Graph_Graph01001->SetMaximum(6.246824);
   Graph_Graph01001->SetDirectory(nullptr);
   Graph_Graph01001->SetStats(0);
   Graph_Graph01001->SetLineWidth(2);
   Graph_Graph01001->SetMarkerStyle(20);
   Graph_Graph01001->SetMarkerSize(1.2);
   Graph_Graph01001->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph01001->GetXaxis()->SetNdivisions(505);
   Graph_Graph01001->GetXaxis()->SetLabelFont(42);
   Graph_Graph01001->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01001->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01001->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01001->GetXaxis()->SetTitleFont(42);
   Graph_Graph01001->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph01001->GetYaxis()->SetLabelFont(42);
   Graph_Graph01001->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01001->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01001->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01001->GetYaxis()->SetTitleFont(42);
   Graph_Graph01001->GetZaxis()->SetLabelFont(42);
   Graph_Graph01001->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01001->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01001->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01001->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01001);
   
   gre->Draw("ap");
   
   Double_t Graph0_fx1002[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph0_fy1002[9] = { 5.795156, 5.462688, 4.887656, 4.056227, 3.289817, 2.563622, 1.998044, 1.56113, 1.278485 };
   Double_t Graph0_fex1002[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph0_fey1002[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Graph0_fx1002,Graph0_fy1002,Graph0_fex1002,Graph0_fey1002);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(21);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph01002 = new TH1F("Graph_Graph01002","Graph",100,0,88);
   Graph_Graph01002->SetMinimum(0.826818);
   Graph_Graph01002->SetMaximum(6.246824);
   Graph_Graph01002->SetDirectory(nullptr);
   Graph_Graph01002->SetStats(0);
   Graph_Graph01002->SetLineWidth(2);
   Graph_Graph01002->SetMarkerStyle(20);
   Graph_Graph01002->SetMarkerSize(1.2);
   Graph_Graph01002->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph01002->GetXaxis()->SetNdivisions(505);
   Graph_Graph01002->GetXaxis()->SetLabelFont(42);
   Graph_Graph01002->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01002->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01002->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01002->GetXaxis()->SetTitleFont(42);
   Graph_Graph01002->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph01002->GetYaxis()->SetLabelFont(42);
   Graph_Graph01002->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01002->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01002->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01002->GetYaxis()->SetTitleFont(42);
   Graph_Graph01002->GetZaxis()->SetLabelFont(42);
   Graph_Graph01002->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01002->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01002->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01002->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01002);
   
   gre->Draw("p ");
   
   Double_t Graph1_fx1003[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph1_fy1003[9] = { 5.75128, 5.433805, 4.853599, 4.041672, 3.277644, 2.556041, 1.996717, 1.571788, 1.292638 };
   Double_t Graph1_fex1003[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph1_fey1003[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Graph1_fx1003,Graph1_fy1003,Graph1_fex1003,Graph1_fey1003);
   gre->SetName("Graph1");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   ci = TColor::GetColor("#0000ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(22);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph11003 = new TH1F("Graph_Graph11003","Graph",100,0,88);
   Graph_Graph11003->SetMinimum(0.8467738);
   Graph_Graph11003->SetMaximum(6.197144);
   Graph_Graph11003->SetDirectory(nullptr);
   Graph_Graph11003->SetStats(0);
   Graph_Graph11003->SetLineWidth(2);
   Graph_Graph11003->SetMarkerStyle(20);
   Graph_Graph11003->SetMarkerSize(1.2);
   Graph_Graph11003->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph11003->GetXaxis()->SetNdivisions(505);
   Graph_Graph11003->GetXaxis()->SetLabelFont(42);
   Graph_Graph11003->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph11003->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph11003->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph11003->GetXaxis()->SetTitleFont(42);
   Graph_Graph11003->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph11003->GetYaxis()->SetLabelFont(42);
   Graph_Graph11003->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph11003->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph11003->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph11003->GetYaxis()->SetTitleFont(42);
   Graph_Graph11003->GetZaxis()->SetLabelFont(42);
   Graph_Graph11003->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph11003->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph11003->GetZaxis()->SetTitleOffset(1);
   Graph_Graph11003->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph11003);
   
   gre->Draw("p ");
   
   Double_t Graph1_fx1004[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph1_fy1004[9] = { 5.75128, 5.433805, 4.853599, 4.041672, 3.277644, 2.556041, 1.996717, 1.571788, 1.292638 };
   Double_t Graph1_fex1004[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph1_fey1004[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Graph1_fx1004,Graph1_fy1004,Graph1_fex1004,Graph1_fey1004);
   gre->SetName("Graph1");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   ci = TColor::GetColor("#0000ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(22);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph11004 = new TH1F("Graph_Graph11004","Graph",100,0,88);
   Graph_Graph11004->SetMinimum(0.8467738);
   Graph_Graph11004->SetMaximum(6.197144);
   Graph_Graph11004->SetDirectory(nullptr);
   Graph_Graph11004->SetStats(0);
   Graph_Graph11004->SetLineWidth(2);
   Graph_Graph11004->SetMarkerStyle(20);
   Graph_Graph11004->SetMarkerSize(1.2);
   Graph_Graph11004->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph11004->GetXaxis()->SetNdivisions(505);
   Graph_Graph11004->GetXaxis()->SetLabelFont(42);
   Graph_Graph11004->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph11004->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph11004->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph11004->GetXaxis()->SetTitleFont(42);
   Graph_Graph11004->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph11004->GetYaxis()->SetLabelFont(42);
   Graph_Graph11004->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph11004->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph11004->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph11004->GetYaxis()->SetTitleFont(42);
   Graph_Graph11004->GetZaxis()->SetLabelFont(42);
   Graph_Graph11004->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph11004->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph11004->GetZaxis()->SetTitleOffset(1);
   Graph_Graph11004->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph11004);
   
   gre->Draw("p ");
   
   Double_t Graph2_fx1005[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph2_fy1005[9] = { 5.511471, 5.186913, 4.632563, 3.866348, 3.09838, 2.432583, 1.892421, 1.469041, 1.187671 };
   Double_t Graph2_fex1005[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph2_fey1005[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Graph2_fx1005,Graph2_fy1005,Graph2_fex1005,Graph2_fey1005);
   gre->SetName("Graph2");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   ci = TColor::GetColor("#00ffff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(23);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph21005 = new TH1F("Graph_Graph21005","Graph",100,0,88);
   Graph_Graph21005->SetMinimum(0.7552907);
   Graph_Graph21005->SetMaximum(5.943851);
   Graph_Graph21005->SetDirectory(nullptr);
   Graph_Graph21005->SetStats(0);
   Graph_Graph21005->SetLineWidth(2);
   Graph_Graph21005->SetMarkerStyle(20);
   Graph_Graph21005->SetMarkerSize(1.2);
   Graph_Graph21005->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph21005->GetXaxis()->SetNdivisions(505);
   Graph_Graph21005->GetXaxis()->SetLabelFont(42);
   Graph_Graph21005->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph21005->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph21005->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph21005->GetXaxis()->SetTitleFont(42);
   Graph_Graph21005->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph21005->GetYaxis()->SetLabelFont(42);
   Graph_Graph21005->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph21005->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph21005->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph21005->GetYaxis()->SetTitleFont(42);
   Graph_Graph21005->GetZaxis()->SetLabelFont(42);
   Graph_Graph21005->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph21005->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph21005->GetZaxis()->SetTitleOffset(1);
   Graph_Graph21005->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph21005);
   
   gre->Draw("p ");
   
   Double_t Graph2_fx1006[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Graph2_fy1006[9] = { 5.511471, 5.186913, 4.632563, 3.866348, 3.09838, 2.432583, 1.892421, 1.469041, 1.187671 };
   Double_t Graph2_fex1006[9] = { 2.5, 2.5, 5, 5, 5, 5, 5, 5, 5 };
   Double_t Graph2_fey1006[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Graph2_fx1006,Graph2_fy1006,Graph2_fex1006,Graph2_fey1006);
   gre->SetName("Graph2");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);

   ci = TColor::GetColor("#00ffff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(23);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph21006 = new TH1F("Graph_Graph21006","Graph",100,0,88);
   Graph_Graph21006->SetMinimum(0.7552907);
   Graph_Graph21006->SetMaximum(5.943851);
   Graph_Graph21006->SetDirectory(nullptr);
   Graph_Graph21006->SetStats(0);
   Graph_Graph21006->SetLineWidth(2);
   Graph_Graph21006->SetMarkerStyle(20);
   Graph_Graph21006->SetMarkerSize(1.2);
   Graph_Graph21006->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph21006->GetXaxis()->SetNdivisions(505);
   Graph_Graph21006->GetXaxis()->SetLabelFont(42);
   Graph_Graph21006->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph21006->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph21006->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph21006->GetXaxis()->SetTitleFont(42);
   Graph_Graph21006->GetYaxis()->SetTitle("#sigma_{LHS} [GeV]");
   Graph_Graph21006->GetYaxis()->SetLabelFont(42);
   Graph_Graph21006->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph21006->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph21006->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph21006->GetYaxis()->SetTitleFont(42);
   Graph_Graph21006->GetZaxis()->SetLabelFont(42);
   Graph_Graph21006->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph21006->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph21006->GetZaxis()->SetTitleOffset(1);
   Graph_Graph21006->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph21006);
   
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
