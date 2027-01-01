#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_5()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:35 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-49.48,-0.7480297,280.3867,4.238835);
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
   
   Double_t Graph0_fx1101[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t Graph0_fy1101[9] = { 0.2073703, 0.4459349, 0.8173887, 1.355993, 1.902689, 2.430978, 2.914855, 3.213217, 3.312529 };
   Double_t Graph0_fex1101[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Graph0_fey1101[9] = { 7.992536e-05, 0.0001843666, 0.0003711781, 0.0007069792, 0.001144706, 0.001684044, 0.002272546, 0.002734579, 0.00341582 };
   TGraphErrors *gre = new TGraphErrors(9,Graph0_fx1101,Graph0_fy1101,Graph0_fex1101,Graph0_fey1101);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_Graph01101 = new TH1F("Graph_Graph01101","Graph",100,0,247.4);
   Graph_Graph01101->SetMinimum(0);
   Graph_Graph01101->SetMaximum(3.989492);
   Graph_Graph01101->SetDirectory(nullptr);
   Graph_Graph01101->SetStats(0);
   Graph_Graph01101->SetLineWidth(2);
   Graph_Graph01101->SetMarkerStyle(20);
   Graph_Graph01101->SetMarkerSize(1.2);
   Graph_Graph01101->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_Graph01101->GetXaxis()->SetNdivisions(505);
   Graph_Graph01101->GetXaxis()->SetLabelFont(42);
   Graph_Graph01101->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01101->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01101->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01101->GetXaxis()->SetTitleFont(42);
   Graph_Graph01101->GetYaxis()->SetTitle("#bar{#sigma} [GeV]");
   Graph_Graph01101->GetYaxis()->SetLabelFont(42);
   Graph_Graph01101->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01101->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01101->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01101->GetYaxis()->SetTitleFont(42);
   Graph_Graph01101->GetZaxis()->SetLabelFont(42);
   Graph_Graph01101->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01101->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01101->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01101->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01101);
   
   
   TF1 *f11102 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11102->SetFillColor(19);
   f11102->SetFillStyle(0);
   f11102->SetMarkerStyle(20);
   f11102->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11102->SetLineColor(ci);
   f11102->SetLineStyle(2);
   f11102->SetLineWidth(2);
   f11102->SetChisquare(44944.71);
   f11102->SetNDF(8);
   f11102->GetXaxis()->SetLabelFont(42);
   f11102->GetXaxis()->SetLabelSize(0.05);
   f11102->GetXaxis()->SetTitleSize(0.05);
   f11102->GetXaxis()->SetTitleOffset(1.4);
   f11102->GetXaxis()->SetTitleFont(42);
   f11102->GetYaxis()->SetLabelFont(42);
   f11102->GetYaxis()->SetLabelSize(0.05);
   f11102->GetYaxis()->SetTitleSize(0.05);
   f11102->GetYaxis()->SetTitleOffset(1.4);
   f11102->GetYaxis()->SetTitleFont(42);
   f11102->SetParameter(0,0.2073703);
   f11102->SetParError(0,0);
   f11102->SetParLimits(0,0.2073703,0.2073703);
   f11102->SetParameter(1,0.5419295);
   f11102->SetParError(1,5.965507e-05);
   f11102->SetParLimits(1,0,0);
   f11102->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11102);
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.45,0.45,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.38,"2024 Au+Au 200 GeV");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.31,"50 - 60 % Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   
   TLegend *leg = new TLegend(0.18,0.8,0.35,0.9,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("f1","k = 0.54 #pm 0.00","l");

   ci = TColor::GetColor("#ff0000");
   entry->SetLineColor(ci);
   entry->SetLineStyle(2);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   leg->Draw();
   c->Modified();
   c->SetSelected(c);
}
