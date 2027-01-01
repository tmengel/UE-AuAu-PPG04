#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_6()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:35 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-49.48,-0.57137,280.3867,3.237763);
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
   
   Double_t Graph0_fx1121[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t Graph0_fy1121[9] = { 0.1681713, 0.3572755, 0.6478481, 1.062178, 1.476107, 1.871451, 2.229495, 2.448869, 2.531121 };
   Double_t Graph0_fex1121[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Graph0_fey1121[9] = { 6.457482e-05, 0.0001493089, 0.0002978287, 0.0005555541, 0.0008821669, 0.001278746, 0.001709957, 0.002054862, 0.002596245 };
   TGraphErrors *gre = new TGraphErrors(9,Graph0_fx1121,Graph0_fy1121,Graph0_fex1121,Graph0_fey1121);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_Graph01121 = new TH1F("Graph_Graph01121","Graph",100,0,247.4);
   Graph_Graph01121->SetMinimum(0);
   Graph_Graph01121->SetMaximum(3.047307);
   Graph_Graph01121->SetDirectory(nullptr);
   Graph_Graph01121->SetStats(0);
   Graph_Graph01121->SetLineWidth(2);
   Graph_Graph01121->SetMarkerStyle(20);
   Graph_Graph01121->SetMarkerSize(1.2);
   Graph_Graph01121->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_Graph01121->GetXaxis()->SetNdivisions(505);
   Graph_Graph01121->GetXaxis()->SetLabelFont(42);
   Graph_Graph01121->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01121->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01121->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01121->GetXaxis()->SetTitleFont(42);
   Graph_Graph01121->GetYaxis()->SetTitle("#bar{#sigma} [GeV]");
   Graph_Graph01121->GetYaxis()->SetLabelFont(42);
   Graph_Graph01121->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01121->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01121->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01121->GetYaxis()->SetTitleFont(42);
   Graph_Graph01121->GetZaxis()->SetLabelFont(42);
   Graph_Graph01121->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01121->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01121->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01121->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01121);
   
   
   TF1 *f11122 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11122->SetFillColor(19);
   f11122->SetFillStyle(0);
   f11122->SetMarkerStyle(20);
   f11122->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11122->SetLineColor(ci);
   f11122->SetLineStyle(2);
   f11122->SetLineWidth(2);
   f11122->SetChisquare(48151.96);
   f11122->SetNDF(8);
   f11122->GetXaxis()->SetLabelFont(42);
   f11122->GetXaxis()->SetLabelSize(0.05);
   f11122->GetXaxis()->SetTitleSize(0.05);
   f11122->GetXaxis()->SetTitleOffset(1.4);
   f11122->GetXaxis()->SetTitleFont(42);
   f11122->GetYaxis()->SetLabelFont(42);
   f11122->GetYaxis()->SetLabelSize(0.05);
   f11122->GetYaxis()->SetTitleSize(0.05);
   f11122->GetYaxis()->SetTitleOffset(1.4);
   f11122->GetYaxis()->SetTitleFont(42);
   f11122->SetParameter(0,0.1681713);
   f11122->SetParError(0,0);
   f11122->SetParLimits(0,0.1681713,0.1681713);
   f11122->SetParameter(1,0.530819);
   f11122->SetParError(1,5.924665e-05);
   f11122->SetParLimits(1,0,0);
   f11122->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11122);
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
      tex = new TLatex(0.45,0.31,"60 - 70 % Central");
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
   TLegendEntry *entry=leg->AddEntry("f1","k = 0.53 #pm 0.00","l");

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
